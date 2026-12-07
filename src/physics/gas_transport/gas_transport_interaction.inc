!> @file gas_transport_interaction.inc
!> @brief Shared Wilke binary interaction coefficient.
!> @details Included by both Wilke binary-factor functions. Evaluate the dimensionless
!> interaction factor from viscosity ratio and gas-constant ratio R_i/R_j.
!> The latter equals the inverse molar-mass ratio M_j/M_i.
        ! Wilke's asymmetric binary factor uses the inverse molar-mass ratio;
        ! positive species viscosities and gas constants define the branch-local formula.
        interaction_factor=(1.0_wp+SQRT(mu_i/mu_j)*ratio**0.25_wp)**2/SQRT(8.0_wp*(1.0_wp+1.0_wp/ratio))
