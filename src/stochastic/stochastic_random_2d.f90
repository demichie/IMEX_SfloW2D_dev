!> @file stochastic_random_2d.f90
!> @brief Reproducibly seeded Gaussian random samples.
!> @details Provides the intrinsic RNG seed expansion and Box-Muller sampling.
!> Callers coordinate draws outside parallel cell sweeps. Nonnegative seeds
!> are reproducible for a compatible compiler/runtime; negative seeds request
!> processor-dependent initialization.

!********************************************************************************
!> @brief Provide reproducibly seeded random samples for stochastic physics.
!> @details Initialize the intrinsic generator during stochastic-workspace setup.
!> Expand nonnegative seeds into the generator's required seed vector; a negative
!> seed requests processor-dependent initialization. Use the Box-Muller transform
!> for Gaussian draws, coordinated outside parallel cell updates by the caller.
!********************************************************************************

MODULE stochastic_random_2d

    USE, INTRINSIC :: iso_fortran_env, ONLY : int64
    USE parameters_2d, ONLY : wp

    IMPLICIT NONE

    PRIVATE

    !> Configured RNG seed; negative values select compiler-dependent initialization.
    ! The canonical layer configuration supplies the seed explicitly.

    PUBLIC :: initialize_stochastic_rng
    PUBLIC :: gaussian_noise

CONTAINS

    !> @brief Initialize the intrinsic generator using the configured stochastic seed.
    !> @details Updates process-wide intrinsic RNG state; call outside parallel
    !>          cell loops to preserve deterministic scheduling of random draws.
    !>
    !> @param[in] stochastic_seed Selected layer seed (negative uses a random seed).
    !> \note Takes stochastic_seed and changes the intrinsic RNG state. A negative seed requests
    !>       processor-dependent initialization.

    SUBROUTINE initialize_stochastic_rng(stochastic_seed)

        !> Selected layer seed (negative uses a random seed).
        INTEGER, INTENT(IN) :: stochastic_seed

        !> Index in the processor RNG seed vector.
        INTEGER :: i

        !> Length of the processor RNG seed vector.
        INTEGER :: seed_size

        !> Seed vector passed to the intrinsic RNG.
        INTEGER, ALLOCATABLE :: seed_state(:)

        !> Integer modulus used to construct representable seed values.
        INTEGER(int64) :: seed_modulus

        IF (stochastic_seed < 0) THEN
            CALL random_seed
            RETURN

        END IF

        CALL random_seed(SIZE=seed_size)
        ALLOCATE(seed_state(seed_size))

        seed_modulus = INT(HUGE(0), int64)

        ! Expand the scalar seed using wide integer arithmetic before conversion.
        DO i = 1, seed_size
            seed_state(i) = INT(MODULO(INT(stochastic_seed, int64) +                                                   &
                104729_int64 * INT(i, int64), seed_modulus))

        END DO

        CALL random_seed(PUT=seed_state)
        DEALLOCATE(seed_state)

    END SUBROUTINE initialize_stochastic_rng

    !> @brief Generate standard-normal samples using Box-Muller transformation.
    !> @details Consumes intrinsic RNG state, so draws must be coordinated
    !>          outside OpenMP cell loops to avoid scheduling dependence.
    !>
    !> @param[in] noise_size Number of independent standard-normal values to generate.
    !> @return Vector of noise_size independent, zero-mean, unit-variance Gaussian samples.
    !>
    !> \note Advances the intrinsic RNG state; generate samples outside OpenMP cell loops to avoid
    !>       schedule-dependent random draws.

    FUNCTION gaussian_noise(noise_size) RESULT(noise)

        !> Number of independent standard-normal values to generate.
        INTEGER, INTENT(IN) :: noise_size

        !> Generated standard normal random samples.
        REAL(wp) :: noise(noise_size)

        !> Independent uniform variates used by the Box-Muller transform.
        REAL(wp) :: uniform_samples(noise_size, 2)

        !> Two times pi, used to map the second uniform variate to an angle.
        REAL(wp), PARAMETER :: two_pi = 2.0_wp * ACOS(-1.0_wp)

        CALL random_number(uniform_samples)

        ! Box-Muller transform. RANDOM_NUMBER returns values in [0,1), so
        ! 1-uniform_samples(:,1) is strictly positive and LOG is well-defined.
        noise = SQRT(-2.0_wp * LOG(1.0_wp - uniform_samples(:, 1))) *                                                  &
            COS(two_pi * uniform_samples(:, 2))

    END FUNCTION gaussian_noise

END MODULE stochastic_random_2d
