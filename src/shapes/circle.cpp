/******     FJSPH (Fuel Jettison Smoothed Particles Hydrodynamics) Code ***********/
/******          Created by Jamie MacLeod, University of Bristol        ***********/

#include "circle.h"

void CircleShape::check_input(SIM const& svar, int& fault)
{
    // Do common input checks.
    ShapeBlock::check_input(svar, fault);

    if (!check_vector(centre))
    {
        printf("ERROR: Block \"%s\" centre position has not been correctly defined.\n", name.c_str());
        fault = 1;
    }

    if (radius < 0)
    {
        printf("ERROR: Block \"%s\" radius has not been correctly defined.\n", name.c_str());
        fault = 1;
    }

    start = centre;
    start -= StateVecD::Constant(radius);
    end = centre;
    end += StateVecD::Constant(radius);

    // TODO - Need to revisit as this is almost certainly not adequate for all configs.
    if (particle_step < 0)
    {
        if (ni < 0)
        {
            std::cout << "Error: Block \"" << name << "\" spacing has not been defined." << std::endl;
            fault = 1;
        }
        else
        {
            /* Use ni as a number along the diameter, so define particle_step off that */
            real di = (2.0 * radius) / real(ni);
            particle_step = di;
        }
    }

    /* Estimate how many points on the Block */
    int npoints;
    size_t ni, nj;
#if SIMDIM == 3
    size_t nk;
#endif
    if (particle_order == 1)
    {
#if SIMDIM == 2
        ni = static_cast<int>(ceil((end[0] - start[0]) / particle_step));
        nj = static_cast<int>(ceil((end[1] - start[1]) / particle_step / sqrt(3.0) * 2.0));
#else
        ni = static_cast<int>(ceil((end[0] - start[0]) / particle_step));
        nj = static_cast<int>(ceil((end[1] - start[1]) / particle_step / sqrt(3.0) * 2.0));
        nk = static_cast<int>(ceil((end[2] - start[2]) / particle_step / sqrt(6.0) * 3.0));
#endif
    }
    else
    {
        ni = static_cast<int>(ceil((end[0] - start[0]) / particle_step));
        nj = static_cast<int>(ceil((end[1] - start[1]) / particle_step));
#if SIMDIM == 3
        nk = static_cast<int>(ceil((end[2] - start[2]) / particle_step));
#endif
    }
    ni = ni > 1 ? ni : 1;
    nj = nj > 1 ? nj : 1;
    ni = ni;
    nj = nj;
    npoints = ni * nj;
#if SIMDIM == 3
    nk = nk > 1 ? nk : 1;
    nk = nk;
    npoints *= nk;
#endif
    npoints = npoints > 1 ? npoints : 1;
    npts = npoints;

/* Multiply by the ratio of circle to square area */
#if SIMDIM == 2
    npts = ceil(real(npts) * M_PI / 4.0);
#else
    npts = ceil(real(npts) * M_PI / 6.0);
#endif

    ShapeBlock::check_input_post(svar);
}

#if SIMDIM == 2
void CircleShape::generate_points()
{
    std::vector<StateVecD> points;

    std::uniform_real_distribution<real> unif(0.0, MEPSILON * dx);
    std::default_random_engine re;

    for (real rad = radius; rad > 0.99 * dx; rad -= dx)
    {
        // % Find spacing to have a well defined surface.
        real dtheta = atan(dx / rad);
        int ncirc = floor(abs(2.0 * M_PI / dtheta));
        dtheta = 2.0 * M_PI / real(ncirc);

        for (real theta = 0.0; theta < 2 * M_PI - 0.5 * dtheta; theta += dtheta)
        { /* Create a ring of points */
            real x = rad * sin(theta);
            real y = rad * cos(theta);

            StateVecD newPoint(x, y);
            newPoint += StateVecD(unif(re), unif(re));
            newPoint = rotmat * newPoint;
            newPoint += centre;
            points.emplace_back(newPoint);
        }
    }

    /* Create centre point */
    StateVecD newPoint(0.0, 0.0);
    newPoint += StateVecD(unif(re), unif(re));
    newPoint = rotmat * newPoint;
    newPoint += centre;
    points.emplace_back(newPoint);

    coords = points;
}
#endif

#if SIMDIM == 3
void CircleShape::generate_points()
{
    std::vector<StateVecD> points;

    std::uniform_real_distribution<real> unif(0.0, MEPSILON * dx);
    std::default_random_engine re;
    // real searchDist = pow2(0.5 * dx - 2.0 * tol * dx);

    real const& radius_sq = radius * radius;

    /* Start by creating a lattice rectangle, then test if point lies inside the circle radius */

    /* Find integer counts of sizes alone each dimension */
    int ni;
    int nj;
    int nk;
    if (particle_order == 1)
    {
        ni = static_cast<int>(ceil((end[0] - start[0]) / dx));
        nj = static_cast<int>(ceil((end[1] - start[1]) / dx / sqrt(3.0) * 2.0));
        nk = static_cast<int>(ceil((end[2] - start[2]) / dx / sqrt(6.0) * 3.0));
    }
    else
    {
        ni = static_cast<int>(ceil((end[0] - start[0]) / dx));
        nj = static_cast<int>(ceil((end[1] - start[1]) / dx));
        nk = static_cast<int>(ceil((end[2] - start[2]) / dx));
    }
    ni = ni > 1 ? ni : 1;
    nj = nj > 1 ? nj : 1;
    nk = nk > 1 ? nk : 1;
    for (int k = 0; k < nk; ++k)
    {
        for (int j = 0; j < nj; ++j)
        {
            for (int i = 0; i < ni; ++i)
            {
                StateVecD newPoint;
                if (particle_order == 1)
                    newPoint = 0.5 * StateVecD(
                                         real(2 * i + ((j + k) % 2)),
                                         sqrt(3.0) * (real(j) + real((k % 2)) / 3.0),
                                         2.0 / 3.0 * sqrt(6.0) * real(k)
                                     );
                else
                    newPoint = StateVecD(real(i), real(j), real(k));

                newPoint *= dx;
                newPoint = rotmat * newPoint;
                newPoint += StateVecD(unif(re), unif(re), unif(re));
                newPoint += start;

                if ((newPoint - centre).squaredNorm() > radius_sq)
                {
                    continue;
                }

                points.push_back(newPoint);

            } /* end k count */
        } /* end j count */
    } /* end i count */

    coords = points;
}
#endif