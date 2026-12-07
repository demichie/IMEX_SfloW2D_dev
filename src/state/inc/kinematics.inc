!> @file kinematics.inc
!> @brief Compute local velocity magnitudes and bed-curvature acceleration.
!> @details Included by update_kinematics_real and update_kinematics_complex. Use the local
!> bed gradient for the slope-induced vertical velocity when enabled and the bed
!> Hessian for the curvature acceleration when enabled. Horizontal speed remains
!> separate from the total speed. Geometry is fixed during complex-step evaluation.
    state%w=0.0_wp
    IF (slope_correction_flag) state%w=state%u*bx+state%v*by
    state%mod_vel_hor=SQRT(state%u**2+state%v**2)
    state%mod_vel_tot_sq=state%u**2+state%v**2+state%w**2
    state%mod_vel_tot=SQRT(state%mod_vel_tot_sq)
    state%curvature_acceleration=0.0_wp
    IF (curvature_term_flag) state%curvature_acceleration=state%u**2*bxx+                                              &
        2.0_wp*state%u*state%v*bxy+state%v**2*byy
