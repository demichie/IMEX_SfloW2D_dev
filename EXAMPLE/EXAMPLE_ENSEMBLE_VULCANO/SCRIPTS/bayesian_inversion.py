"""Compare observed and simulated grids and reweight the sampled prior."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm, to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.integrate import trapezoid
from scipy.stats import gaussian_kde, truncnorm

from process_maps import read_asc_file, same_grid
from sobol_design import expected_sample_count


def read_grid(path):
    if path.suffix.lower() != '.asc':
        raise ValueError(f'Expected an ESRI ASCII raster: {path}')
    grid, header = read_asc_file(path, dtype=np.float64)
    if grid is None or not np.isfinite(grid[~np.isnan(grid)]).all():
        raise ValueError(f'Could not read a valid raster: {path}')
    return grid, header


def member_raster(member_dir, template, snapshot_time=None):
    """Resolve the requested field at the last recorded snapshot, or an exact path."""
    requested = Path(template)
    if requested.is_absolute() or '..' in requested.parts:
        raise ValueError('simulated_raster must be relative to each member directory.')
    if '{final_index}' not in template:
        return member_dir / requested, None

    output_dir, separator, _ = template.partition('/snapshots/')
    if not separator:
        raise ValueError('{final_index} requires a path under the run snapshots directory.')
    manifest = pd.read_csv(member_dir / output_dir / 'metadata/output_manifest.csv')
    if snapshot_time is not None:
        manifest = manifest[np.isclose(manifest['time_seconds'], snapshot_time, rtol=0, atol=1e-8)]
        if len(manifest) != 1:
            raise ValueError(f'{member_dir.name}: no unique saved snapshot at {snapshot_time:g} s.')
    row = manifest.iloc[-1]
    index, time = int(row['snapshot_index']), float(row['time_seconds'])
    if index < 0 or not np.isfinite(time):
        raise ValueError(f'Invalid final snapshot in {member_dir.name}.')
    pattern = template.replace('{final_index}', f'{index:04d}')
    candidates = sorted(member_dir.glob(pattern))
    if len(candidates) != 1:
        raise ValueError(f'{member_dir.name}: expected one raster for {pattern}, found {len(candidates)}.')
    return candidates[0], time


def compare(simulated, observed, settings):
    active_sim = simulated > settings['simulated_threshold']
    active_obs = observed > settings['observed_threshold']
    hits = np.count_nonzero(active_sim & active_obs)
    false_alarm = np.count_nonzero(active_sim & ~active_obs)
    missed = np.count_nonzero(~active_sim & active_obs)
    clear = observed.size - hits - false_alarm - missed
    union = hits + false_alarm + missed
    iou = hits / union if union else 1.0

    if settings['mode'] == 'binary':
        sensitivity = settings['sensitivity']
        specificity = settings['specificity']
        log_likelihood = (
            hits * np.log(sensitivity) + false_alarm * np.log1p(-sensitivity)
            + clear * np.log(specificity) + missed * np.log1p(-specificity)
        )
        rmse = None
    else:
        if settings.get('apply_thresholds', False):
            simulated = np.where(active_sim, simulated, 0.0)
            observed = np.where(active_obs, observed, 0.0)
        residual = simulated - observed
        rmse = np.sqrt(np.mean(residual**2))
        log_likelihood = -0.5 * np.sum((residual / settings['sigma'])**2)

    # Temper the pixel likelihood to the specified effective spatial sample size.
    return log_likelihood * (settings['effective_cells'] / observed.size), iou, rmse


def validate_settings(config, observed_cells):
    required = {'mode', 'observed_raster', 'simulated_raster', 'effective_cells'}
    mode = config.get('mode')
    if mode == 'binary':
        required.update(('sensitivity', 'specificity'))
    elif mode == 'scalar':
        required.add('sigma')
    else:
        raise ValueError('mode must be "binary" or "scalar".')
    missing = required - config.keys()
    if missing:
        raise ValueError(f'Missing inversion settings: {", ".join(sorted(missing))}.')
    settings = {'simulated_threshold': 0.0, 'observed_threshold': 0.0, 'simulated_nodata': 'error', **config}
    settings.setdefault('apply_thresholds', False)
    if not isinstance(settings['apply_thresholds'], bool):
        raise ValueError('apply_thresholds must be a JSON boolean.')
    for key in ('effective_cells', 'simulated_threshold', 'observed_threshold'):
        settings[key] = float(settings[key])
        if not np.isfinite(settings[key]):
            raise ValueError(f'{key} must be finite.')
    if not 0 < settings['effective_cells'] <= observed_cells:
        raise ValueError('effective_cells must be positive and no larger than the valid observation count.')
    if settings['simulated_nodata'] not in ('error', 'zero'):
        raise ValueError('simulated_nodata must be "error" or "zero".')
    settings['isochrone_times'] = sorted(set(map(float, settings.get('isochrone_times', []))))
    if settings['isochrone_times']:
        if '{final_index}' not in settings['simulated_raster']:
            raise ValueError('isochrone_times requires a simulated_raster snapshot template.')
        if not all(np.isfinite(t) and t >= 0 for t in settings['isochrone_times']):
            raise ValueError('isochrone_times must contain finite, nonnegative snapshot times.')
    if mode == 'binary':
        for key in ('sensitivity', 'specificity'):
            settings[key] = float(settings[key])
            if not 0 < settings[key] < 1:
                raise ValueError(f'{key} must be strictly between zero and one.')
    else:
        settings['sigma'] = float(settings['sigma'])
        if not np.isfinite(settings['sigma']) or settings['sigma'] <= 0:
            raise ValueError('sigma must be positive and finite.')
    return settings


def inversion_parameters(scores, parameters):
    """Add log coordinates to the scores and return priors in sampling coordinates."""
    coordinates = []
    for parameter in parameters:
        if parameter.get('distribution') != 'log':
            coordinates.append(parameter)
            continue
        name = parameter['name']
        values = scores[name].to_numpy(dtype=float)
        lower, upper = parameter['range']
        if not 0 < lower < upper or np.any(values <= 0):
            raise ValueError(f'Log parameter {name} requires positive samples and a positive prior range.')
        coordinate = f'log10({name})'
        scores[coordinate] = np.log10(values)
        coordinates.append({**parameter, 'name': coordinate, 'distribution': 'linear',
                            'range': [np.log10(lower), np.log10(upper)]})
    return coordinates


def log_prior(values, parameter):
    """Prior density per unit of the coordinate supplied to the inversion."""
    lower, upper = parameter['range']
    distribution = parameter.get('distribution', 'linear')
    if not lower < upper or np.any((values < lower) | (values > upper)):
        raise ValueError(f"Samples for {parameter['name']} must lie inside the prior range.")
    if distribution == 'linear':
        return np.full_like(values, -np.log(upper - lower))
    if distribution == 'truncnorm':
        mean, sigma = parameter['mean'], parameter['std_dev']
        return truncnorm.logpdf(values, (lower - mean) / sigma, (upper - mean) / sigma, loc=mean, scale=sigma)
    raise ValueError(f'Unsupported prior distribution: {distribution}.')


def plot_density(ax, x, values, weights, median, color):
    supported = weights > 0
    if np.unique(values[supported]).size > 1 and np.dot(weights, weights) < 1 - 1e-10:
        try:
            kde = gaussian_kde(values[supported], weights=weights[supported])
            density = kde(x) + kde(2 * x[0] - x) + kde(2 * x[-1] - x)
            area = trapezoid(density, x)
            if np.isfinite(area) and area > 0 and np.sqrt(kde.covariance[0, 0]) >= x[1] - x[0]:
                ax.plot(x, density / area, color=color, lw=2)
                return
        except (ValueError, np.linalg.LinAlgError):
            pass
    ax.scatter([median], [0], color=color, marker='^', zorder=5)


def posterior_summary(scores, parameters, analyses):
    cols = min(3, len(parameters))
    rows = (len(parameters) + cols - 1) // cols
    fig, grid = plt.subplots(rows, cols, figsize=(4.5 * cols, 3.2 * rows + 0.9), squeeze=False)
    axes = grid.ravel()
    summary = []
    primary = analyses[-1]
    for parameter, ax in zip(parameters, axes):
        name = parameter['name']
        values = scores[name].to_numpy(dtype=float)
        order = np.argsort(values)
        lower, upper = parameter['range']
        x = np.linspace(lower, upper, 401)
        ax.fill_between(x, np.exp(log_prior(x, parameter)), color='#66788a', alpha=.23)
        for analysis in analyses:
            weights = analysis['weights']
            cdf = np.minimum(np.cumsum(weights[order]), 1.0)
            p05, p25, median, p75, p95 = values[order][np.searchsorted(cdf, [.05, .25, .50, .75, .95])]
            mean = np.dot(values, weights)
            std = np.sqrt(np.dot((values - mean)**2, weights))
            best, map_value = analysis['best'][name], analysis['map'][name]
            summary.append([analysis['label'], name, mean, std, p05, p25, median, p75, p95, best, map_value])
            if analysis is primary:
                ax.axvspan(p05, p95, color='#70bce3', alpha=.35)
                ax.axvline(mean, color='#555b63', ls=':', lw=1.6)
                ax.axvline(map_value, color='#08778b', lw=2.2)
                ax.axvline(best, color='#265fb2', ls='--', lw=1.2)
            plot_density(ax, x, values, weights, median, analysis['color'])
        ax.set(xlabel=name, ylabel='Density', xlim=(lower, upper), ylim=(0, None))
        ax.grid(axis='y', alpha=.16)
    for ax in axes[len(parameters):]:
        ax.set_visible(False)
    handles = [
        plt.Rectangle((0, 0), 1, 1, fc='#66788a', alpha=.23, label='Prior'),
        *[Line2D([], [], color=a['color'], lw=2, marker='^', label=a['label']) for a in analyses],
        plt.Rectangle((0, 0), 1, 1, fc='#70bce3', alpha=.35, label='90% credible interval'),
        Line2D([], [], color='#555b63', ls=':', label='Posterior mean'),
        Line2D([], [], color='#265fb2', ls='--', label='Best fit'),
        Line2D([], [], color='#08778b', lw=2.2, label='Sampled MAP'),
    ]
    fig.legend(handles=handles, loc='lower center', ncol=3, frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, .20, 1, 1))
    columns = ['Constraint', 'Parameter', 'Mean', 'SD', 'P05', 'P25', 'Median', 'P75', 'P95', 'Best fit', 'Sampled MAP']
    table = pd.DataFrame(summary, columns=columns)
    if len(analyses) == 1:
        table = table.drop(columns='Constraint')
    return table, fig


def footprint_figure(observed, simulated, header, settings, background, isochrones, title):
    x, y, cell = (header[key] for key in ('xllcorner', 'yllcorner', 'cellsize'))
    nrows, ncols = simulated.shape
    extent = (x, x + ncols * cell, y, y + nrows * cell)
    xx = x + (np.arange(ncols) + .5) * cell
    yy = y + (nrows - np.arange(nrows) - .5) * cell
    fig, ax = plt.subplots(figsize=(7, 6), layout='constrained')
    if background is not None:
        shade, shade_extent = background
        ax.imshow(shade, extent=shade_extent, cmap='gray', alpha=.72)
    valid = np.isfinite(observed)
    field = np.where(valid & (simulated > settings['simulated_threshold']), simulated, np.nan)
    finite = field[np.isfinite(field)]
    if finite.size:
        norm = None
        if np.min(finite) > 0 and np.ptp(finite) > 0:
            norm = LogNorm(vmin=np.min(finite), vmax=np.max(finite))
        image = ax.imshow(field, extent=extent, cmap='magma', norm=norm, alpha=.82)
        fig.colorbar(image, ax=ax, shrink=.72, label='Simulated value (raster units)')

    handles = []
    if min(nrows, ncols) >= 2:
        footprint = np.where(valid, observed > settings['observed_threshold'], np.nan)
        if np.any(footprint == 0) and np.any(footprint == 1):
            ax.contour(xx, yy, footprint, levels=[.5], colors=['#f18b22'], linewidths=2)
            handles.append(Line2D([], [], color='#f18b22', lw=2, label='Observed outline'))
        for (time, grid), color in zip(isochrones, plt.cm.tab10(np.linspace(0, 1, len(isochrones)))):
            active = np.where(valid, np.nan_to_num(grid, nan=0) > settings['simulated_threshold'], np.nan)
            if np.any(active == 0) and np.any(active == 1):
                ax.contour(xx, yy, active, levels=[.5], colors=[color], linewidths=1.4, linestyles='--')
                handles.append(Line2D([], [], color=color, ls='--', label=f'{time:g} s'))
    if handles:
        ax.legend(handles=handles, loc='upper left', framealpha=.9)
    ax.set(title=title, xlim=extent[:2], ylim=extent[2:], xlabel='Easting (m)', ylabel='Northing (m)')
    ax.set_aspect('equal')
    ax.ticklabel_format(useOffset=False, style='plain')
    return fig


def footprint_boundary(mask, x, top, cell):
    """Return the exposed pixel edges, including edges along the grid boundary."""
    rows, cols = np.nonzero(np.diff(np.pad(mask, ((1, 1), (0, 0))), axis=0))
    left = x + cols * cell
    level = top - rows * cell
    horizontal = np.stack((np.column_stack((left, level)),
                           np.column_stack((left + cell, level))), axis=1)
    rows, cols = np.nonzero(np.diff(np.pad(mask, ((0, 0), (1, 1))), axis=1))
    edge = x + cols * cell
    upper = top - rows * cell
    vertical = np.stack((np.column_stack((edge, upper)),
                         np.column_stack((edge, upper - cell))), axis=1)
    return np.concatenate((horizontal, vertical))


def overlap_figure(observed, simulated, header, settings, background, best_id):
    x, y, cell = (header[key] for key in ('xllcorner', 'yllcorner', 'cellsize'))
    nrows, ncols = observed.shape
    top = y + nrows * cell
    extent = (x, x + ncols * cell, y, top)
    valid = np.isfinite(observed)
    layers = (
        (valid & (observed > settings['observed_threshold']), '#f08c31', '#9c470f', 2.2, 'Observed extent'),
        (valid & (simulated > settings['simulated_threshold']), '#5269d7', '#263e98', 1.2,
         f'Best-fit member {best_id}'),
    )
    fig, ax = plt.subplots(figsize=(7, 6), layout='constrained')
    if background is not None:
        shade, shade_extent = background
        ax.imshow(shade, extent=shade_extent, cmap='gray', alpha=.72)

    fill_alpha = .45
    for mask, color, _, _, _ in layers:
        rgba = np.empty((*mask.shape, 4))
        rgba[..., :3] = to_rgb(color)
        rgba[..., 3] = fill_alpha * mask
        ax.imshow(rgba, extent=extent, interpolation='nearest')

    handles = []
    overlap_color = np.ones(3)
    for mask, color, edge, width, label in layers:
        segments = footprint_boundary(mask, x, top, cell)
        ax.add_collection(LineCollection(segments, colors=edge, linewidths=width,
                                         linestyles='solid', capstyle='round'))
        rgb = np.array(to_rgb(color))
        handles.append(Patch(facecolor=(*rgb, fill_alpha), edgecolor=edge, label=label))
        overlap_color = (1 - fill_alpha) * overlap_color + fill_alpha * rgb
    handles.append(Patch(facecolor=overlap_color, edgecolor='none', label='Overlap'))
    ax.legend(handles=handles, loc='upper left', framealpha=.95)
    ax.set(title='Observed and best-fit footprints', xlim=extent[:2], ylim=extent[2:],
           xlabel='Easting (m)', ylabel='Northing (m)')
    ax.set_aspect('equal')
    ax.ticklabel_format(useOffset=False, style='plain')
    return fig


def comparison_figure(observed, simulated, header, settings):
    x, y = header['xllcorner'], header['yllcorner']
    cell = header['cellsize']
    extent = (x, x + header['ncols'] * cell, y, y + header['nrows'] * cell)
    mask = np.isnan(observed)
    if settings['mode'] == 'binary':
        left = (observed > settings['observed_threshold']).astype(float)
        right = (simulated > settings['simulated_threshold']).astype(float)
        vmin, vmax = 0, 1
    else:
        left, right = observed, simulated
        if settings.get('apply_thresholds', False):
            left = np.where(observed > settings['observed_threshold'], observed, 0.0)
            right = np.where(simulated > settings['simulated_threshold'], simulated, 0.0)
        vmin = min(np.nanmin(left), np.min(right[~mask]))
        vmax = max(np.nanmax(left), np.max(right[~mask]))
    right = np.where(mask, np.nan, right)
    left = np.where(mask, np.nan, left)
    difference = right - left
    limit = np.nanmax(np.abs(difference)) or 1.0
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), layout='constrained')
    for ax, grid, title in zip(axes[:2], (left, right), ('Observation', 'Best member')):
        image = ax.imshow(grid, extent=extent, vmin=vmin, vmax=vmax)
        ax.set_title(title)
    fig.colorbar(image, ax=axes[:2], shrink=0.8)
    image = axes[2].imshow(difference, extent=extent, cmap='RdBu_r', vmin=-limit, vmax=limit)
    axes[2].set_title('Simulated minus observed')
    fig.colorbar(image, ax=axes[2], shrink=0.8)
    for ax in axes:
        ax.ticklabel_format(useOffset=False, style='plain')
        ax.tick_params(axis='x', labelrotation=30)
    return fig


def read_comparable_grid(path, dataset):
    grid, header = read_grid(path)
    if not same_grid(header, dataset['header']):
        raise ValueError(f'Raster grid does not match the observation: {path}')
    if np.isnan(grid[dataset['valid']]).any():
        if dataset['settings']['simulated_nodata'] == 'error':
            raise ValueError(f'Simulated NoData overlaps valid observations: {path}')
        grid = np.nan_to_num(grid, nan=0.0)
    return grid


def score_dataset(config, matches, root):
    observation_path = config.get('observed_raster')
    if not observation_path:
        raise ValueError('observed_raster is required.')
    observed_grid, header = read_grid(root / observation_path)
    valid = np.isfinite(observed_grid)
    observed = observed_grid[valid].astype(float)
    if not observed.size:
        raise ValueError('The observed raster has no valid cells.')
    settings = validate_settings(config, observed.size)
    dataset = {
        'observed_raster': observation_path, 'simulated_raster': settings['simulated_raster'],
        'observed_cells': int(observed.size), 'effective_cells': settings['effective_cells'],
        'observed_grid': observed_grid, 'header': header, 'valid': valid, 'settings': settings,
        'final_time': None,
    }
    records = []
    for sample_id in matches['sample_id']:
        member = root / 'ENSEMBLE_RUNS' / f'ensemble.{sample_id:05d}'
        path, time = member_raster(member, settings['simulated_raster'])
        if time is not None:
            previous = dataset['final_time']
            if previous is not None and not np.isclose(time, previous, rtol=0, atol=1e-8):
                raise ValueError('Final snapshot times differ between members.')
            dataset['final_time'] = time
        grid = read_comparable_grid(path, dataset)
        score, iou, rmse = compare(grid[valid].astype(float), observed, settings)
        if not np.isfinite(score):
            raise ValueError(f'Nonfinite log likelihood for {member.name}. Check the error settings.')
        records.append((sample_id, score, iou, rmse))
    return dataset, pd.DataFrame(records, columns=['sample_id', 'log_likelihood', 'iou', 'rmse'])


def save_comparison(dataset, root, best_id, overlay_id, save_figure, background, suffix, use_map):
    settings = dataset['settings']
    def raster_at(sample_id):
        member = root / 'ENSEMBLE_RUNS' / f'ensemble.{sample_id:05d}'
        path, _ = member_raster(member, settings['simulated_raster'])
        return member, read_comparable_grid(path, dataset)

    _, best_grid = raster_at(best_id)
    dataset['comparison_plot'] = save_figure(
        comparison_figure(dataset['observed_grid'], best_grid, dataset['header'], settings),
        'bayesian_comparison' + suffix,
    )
    dataset['overlap_plot'] = save_figure(
        overlap_figure(dataset['observed_grid'], best_grid, dataset['header'],
                       settings, background, best_id),
        'bayesian_overlap' + suffix,
    )
    overlay_dir, overlay_grid = raster_at(overlay_id)
    isochrones = []
    for time in settings['isochrone_times']:
        path, _ = member_raster(overlay_dir, settings['simulated_raster'], snapshot_time=time)
        isochrones.append((time, read_comparable_grid(path, dataset)))
    title = f"Sampled MAP, member {overlay_id}" if use_map else f"Best fit, member {overlay_id}"
    dataset['footprint_plot'] = save_figure(
        footprint_figure(dataset['observed_grid'], overlay_grid, dataset['header'], settings,
                         background, isochrones, title),
        'bayesian_footprint' + suffix,
    )


def run_inversion(config, samples, parameters, completed_ids, root, plots_dir, save_figure, background=None):
    parameter_names = [p['name'] for p in parameters]
    if not parameters or any(p['type'] != 'continuous' for p in parameters):
        raise ValueError('Raster inversion requires continuous sampled parameters.')
    matches = samples.loc[samples['sample_id'].isin(completed_ids), ['sample_id', *parameter_names]]
    if not np.isfinite(matches[parameter_names].to_numpy(dtype=float)).all():
        raise ValueError('Completed members must have finite numeric parameters.')

    joint = config.get('mode') == 'joint'
    specs = [('', 'Posterior', '#252a31', config)]
    if joint:
        specs = [
            ('extent', 'Extent only', '#d97510', {**config['extent'], 'mode': 'binary'}),
            ('thickness', 'Thickness only', '#008b68', {**config['thickness'], 'mode': 'scalar'}),
        ]
    datasets = []
    scores = matches.copy()
    for key, label, color, settings in specs:
        dataset, metrics = score_dataset(settings, matches, root)
        dataset.update(key=key, label=label, color=color)
        datasets.append(dataset)
        if joint:
            metrics = metrics.rename(columns={name: f'{name}_{key}' for name in ('log_likelihood', 'iou', 'rmse')})
        scores = scores.merge(metrics, on='sample_id', validate='one_to_one')
    if joint:
        times = [d['final_time'] for d in datasets if d['final_time'] is not None]
        if len(times) == 2 and not np.isclose(times[0], times[1], rtol=0, atol=1e-8):
            raise ValueError('Joint inversion requires the same final time for both snapshot fields.')
        scores['log_likelihood'] = scores['log_likelihood_extent'] + scores['log_likelihood_thickness']
        if not np.isfinite(scores['log_likelihood']).all():
            raise ValueError('Nonfinite joint log likelihood. Check the error settings.')

    expected = expected_sample_count(parameters)
    result = {
        'mode': config['mode'], 'datasets': datasets, 'members': len(scores),
        'expected_members': expected,
    }
    if not joint:
        result.update(datasets[0])
    if scores.empty:
        return result

    scores = scores.sort_values('log_likelihood', ascending=False, kind='stable')
    coordinates = inversion_parameters(scores, parameters)
    result['log_parameters'] = [
        p['name'] for p in parameters if p.get('distribution') == 'log'
    ]
    result['best'] = scores.iloc[0].to_dict()
    best_id = int(result['best']['sample_id'])
    result['best']['sample_id'] = best_id
    complete = (len(samples) == expected and set(samples['sample_id']) == set(range(expected))
                and set(scores['sample_id']) == set(range(expected)))
    analyses = []
    if complete:
        log_prior_density = sum(log_prior(scores[p['name']].to_numpy(dtype=float), p) for p in coordinates)
        constraints = [(key, label, color) for key, label, color, _ in specs]
        if joint:
            constraints.append(('', 'Joint posterior', '#252a31'))
        for key, label, color in constraints:
            suffix = f'_{key}' if key else ''
            likelihood = scores[f'log_likelihood{suffix}'].to_numpy()
            weights = np.exp(likelihood - likelihood.max())
            weights /= weights.sum()
            density = likelihood + log_prior_density
            scores[f'posterior_weight{suffix}'] = weights
            scores[f'log_posterior_density{suffix}'] = density
            analyses.append({
                'label': label, 'color': color, 'weights': weights,
                'best': scores.iloc[np.argmax(likelihood)], 'map': scores.iloc[np.argmax(density)],
                'ess': 1.0 / np.dot(weights, weights),
            })
        primary = analyses[-1]
        result['ess'] = primary['ess']
        result['map_sample_id'] = int(primary['map']['sample_id'])
        result['posterior_sets'] = [
            {'label': a['label'], 'ess': a['ess'], 'best_id': int(a['best']['sample_id']),
             'map_id': int(a['map']['sample_id'])} for a in analyses
        ]
        summary, figure = posterior_summary(scores, coordinates, analyses)
        result['summary'] = summary.to_markdown(index=False, floatfmt='.4g')
        result['posterior_plot'] = save_figure(figure, 'bayesian_posterior')
        plots_dir.mkdir(parents=True, exist_ok=True)
        summary_path = plots_dir / 'bayesian_parameter_summary.csv'
        summary.to_csv(summary_path, index=False)
        result['summary_path'] = summary_path.relative_to(root).as_posix()

    overlay_id = result.get('map_sample_id', best_id)
    for dataset in datasets:
        suffix = '_' + dataset['key'] if joint else ''
        dataset['iou'] = result['best'][f'iou{suffix}']
        dataset['rmse'] = (
            result['best'][f'rmse{suffix}'] if dataset['settings']['mode'] == 'scalar' else None
        )
        save_comparison(dataset, root, best_id, overlay_id, save_figure, background, suffix, complete)
    if not joint:
        result.update(datasets[0])

    plots_dir.mkdir(parents=True, exist_ok=True)
    scores_path = plots_dir / 'bayesian_member_scores.csv'
    scores.to_csv(scores_path, index=False)
    result['scores_path'] = scores_path.relative_to(root).as_posix()
    return result
