#include "shared_euler.h"
#include "eulerian_1d.h"
#include "lagrangian_1d.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "io.h"


int main()
{
    double gamma = 1.4;
    int gridSize = 1600;
    //introduce ghost cells for WENO3 since out original indexing had 0 and gsize-1 as physical cells
    // that remained unchanged... instead cells 0,1 & N+2,N+3 are L and R ghost cells
    int totalSize = gridSize + 2 * NGHOST;
    double x_min_shu = -5;
    double x_max_shu = 5;
    double x_min_sod = 0;
    double x_max_sod = 1;


    //***********************************************************|
    //              SOD TEST & SOD ICs                           |
    //***********************************************************|
    //
    // PrimitiveStateVector W1 = {1.0, 0, 1.0};
    // PrimitiveStateVector W2 = {0.125, 0, 0.1};
    //
    // ConservedStateVector U = prim_to_conserved(W1,gamma);
    // ConservedStateVector U2 = prim_to_conserved(W2,gamma);
    // ConservedStateVector *U_CELL = malloc(totalSize * sizeof(ConservedStateVector));
    // PhysicalFluxVector *F_HAT_CELL = malloc( (totalSize - 1) * sizeof(PhysicalFluxVector));
    //
    // init_sod_grid_1d(U_CELL,U,U2,gridSize,x_min_sod,x_max_sod);
    // compute_euler_fluxes(U_CELL,F_HAT_CELL,gridSize,gamma);
    // update_euler_grid(U_CELL,F_HAT_CELL,gridSize,gamma,0.2,x_min_sod,x_max_sod,false);
    // free(U_CELL);
    // free(F_HAT_CELL);


    //**********************************************************|
    //          SHU OSHER TEST & ICs                            |
    //**********************************************************|

    // PrimitiveStateVector W1 = {3.857143, 2.629369, 10.33333};
    // //rho is converted to init_shu_osher_1d
    // PrimitiveStateVector W2 = {1, 0, 1};
    //
    // ConservedStateVector U = prim_to_conserved(W1,gamma);
    // ConservedStateVector U2 = prim_to_conserved(W2,gamma);
    // ConservedStateVector *U_CELL = malloc(totalSize * sizeof(ConservedStateVector));
    // PhysicalFluxVector *F_HAT_CELL = malloc( (totalSize - 1) * sizeof(PhysicalFluxVector));
    //
    // init_shu_osher_1d(U_CELL,U,U2,gridSize,x_min_shu,x_max_shu);
    // update_euler_grid(U_CELL,F_HAT_CELL,gridSize,gamma,1.8,x_min_shu,x_max_shu,false);
    // free(U_CELL);
    // free(F_HAT_CELL);

    // double out1 = weno3_left(1,1,10);
    // double out2 = weno3_right(10,1,1);
    // printf("%lf",out2);
    //
    // // CONSTANT TEST CASE
    // PrimitiveStateVector W1 = {1.0, 1.0, 1.0};
    // PrimitiveStateVector W2 = {1.0, 1.0, 1.0};
    //
    // ConservedStateVector U = prim_to_conserved(W1,gamma);
    // ConservedStateVector U2 = prim_to_conserved(W2,gamma);
    // ConservedStateVector *U_CELL = malloc(totalSize * sizeof(ConservedStateVector));
    // PhysicalFluxVector *F_HAT_CELL = malloc( (totalSize - 1) * sizeof(PhysicalFluxVector));
    //
    // init_sod_grid_1d(U_CELL,U,U2,gridSize,x_min_sod,x_max_sod);
    // update_euler_grid(U_CELL,F_HAT_CELL,gridSize,gamma,0.2,x_min_sod,x_max_sod);
    // free(U_CELL);
    // free(F_HAT_CELL);

    //**********************************************************************|
    //          Kadioglu,Sussman et al.                                     |
    //          Smooth test                                                 |
    // https://www.sciencedirect.com/science/article/pii/S0021999105001798  |
    //**********************************************************************|
    // double x_min_smooth = 0.0;
    // double x_max_smooth = 1.0;
    //
    // int smoothGridSize = 3200;
    // int smoothTotalSize = smoothGridSize + 2 * NGHOST;
    //
    // ConservedStateVector *U_CELL =
    //     malloc(smoothTotalSize * sizeof(ConservedStateVector));
    //
    // PhysicalFluxVector *F_HAT_CELL =
    //     malloc((smoothTotalSize - 1) * sizeof(PhysicalFluxVector));
    //
    // init_smoothtest_1d(U_CELL, smoothGridSize, x_min_smooth,
    //                    x_max_smooth, gamma);
    //
    // //initial sound speed
    // double c0 = sqrt(gamma * 1.0e6 / 1.0e-3);
    //
    // //one acoustic crossing of the domain
    // double t_final = 1.0 / c0;
    //
    // update_euler_grid(U_CELL, F_HAT_CELL, smoothGridSize,
    //     gamma, t_final, x_min_smooth, x_max_smooth, 1);
    //
    // free(U_CELL);
    // free(F_HAT_CELL);
    //


    //**********************************************************|
    //          Particle testing                                |
    //**********************************************************|
    // int particleCount = 16;
    // ParticleStruct particles[16];
    //
    // initial_particle_system(particles,particleCount,0,1);


    // for (int i = 0; i < particleCount; i++)
    // {
    //     printf("Particle %d: x = %lf, V = %lf\n",
    //            i, particles[i].pos, particles[i].volume);
    // }
    // double xi = 0.0, xj = 0.8;
    //
    // double h = 0.4;
    // double W = wendland_c4_1d(xi,xj,h);
    // double derivW = wendland_c4_deriv_1d(xi,xj,h);
    // printf("\n W = %lf \n W deriv = %lf",W,derivW);

    // for (int i = 0; i < particleCount; i++)
    // {
    //     // same velo
    //     // PrimitiveStateVector W = {1.0,1.0,1.0};
    //
    //     // expansion test
    //     // PrimitiveStateVector W = {1.0,particles[i].pos,1.0};
    //
    //     // compression test
    //     PrimitiveStateVector W = {1.0,-particles[i].pos,1.0};
    //     particles[i].U = prim_to_conserved(W,gamma);
    // }
    //
    // double dVdt = compute_volume_RHS(
    //     particles,8,particleCount);
    //
    // printf("dV/dt = %.10lf\n",dVdt);

    // FLux testing
    // PrimitiveStateVector W = {1.0,2.0,2.0};
    // double w = 2.0;
    //
    // ConservedStateVector U = prim_to_conserved(W,gamma);
    //
    // PhysicalFluxVector H = lagrangian_flux(
    //     U,W.velocity,gamma);
    // PhysicalFluxVector H_HAT = lagrangian_rusanov_flux(U,U,gamma,w);
    //
    // printf("Mass flux: %lf\n",H.mass_flux);
    // printf("Momentum flux: %lf\n",H.momentum_flux);
    // printf("Energy flux: %lf\n",H.energy_flux);
    // printf("Rusanov Mass flux: %lf\n",H_HAT.mass_flux);
    // printf("Rusanov Momentum flux: %lf\n",H_HAT.momentum_flux);
    // printf("Rusanov Energy flux: %lf\n",H_HAT.energy_flux);

    //constant flow test
    // int particleCount = 16;
    // ParticleStruct particles[16];
    //
    // initial_particle_system(
    //     particles, particleCount, 0, 1);

    // for (int i = 0; i < particleCount; i++)
    // {
    //     PrimitiveStateVector W = {1.0, 2.0, 2.0};
    //
    //     particles[i].U = prim_to_conserved(W, gamma);
    // }
    // for (int i = 0; i < particleCount; i++)
    // {
    //     PrimitiveStateVector W;
    //
    //     if (particles[i].pos < 0.5)
    //     {
    //         W = (PrimitiveStateVector){1.0, 0.0, 1.0};
    //     }
    //     else
    //     {
    //         W = (PrimitiveStateVector){0.125, 0.0, 1.0};
    //     }
    //
    //     particles[i].U = prim_to_conserved(W, gamma);
    // }

    //uniform
    // for (int i = 0; i < particleCount; i++)
    // {
    //     PrimitiveStateVector W = {1.0, 2.0, 1.0};
    //
    //     particles[i].U = prim_to_conserved(W, gamma);
    // }

    //liner expansion
    // for (int i = 0; i < particleCount; i++)
    // {
    //     PrimitiveStateVector W = {
    //         1.0, particles[i].pos, 1.0
    //     };
    //
    //     particles[i].U = prim_to_conserved(W, gamma);
    // }

    //linear compression
    // for (int i = 0; i < particleCount; i++)
    // {
    //     PrimitiveStateVector W = {
    //         1.0, -particles[i].pos, 1.0
    //     };
    //
    //     particles[i].U = prim_to_conserved(W, gamma);
    // }

    // ConservedStateVector RHS = compute_conserved_RHS(
    //     particles, 8, particleCount, gamma);
    //
    // double totalMassRHS = 0.0;
    //
    // for (int i = 0; i < particleCount; i++)
    // {
    //     ConservedStateVector RHS = compute_conserved_RHS(
    //         particles, i, particleCount, gamma);
    //
    //     printf("Particle %d: Mass RHS = %.10lf\n",
    //            i, RHS.rho);
    //
    //     totalMassRHS += RHS.rho;
    // }
    //
    //     initial_particle_system(
    //         particles, particleCount, 0, 1);
    //
    //     for (int i = 0; i < particleCount; i++)
    //     {
    //         PrimitiveStateVector W;
    //
    //         if (particles[i].pos < 0.5)
    //         {
    //             W = (PrimitiveStateVector){1.0, 0.0, 1.0};
    //         }
    //         else
    //         {
    //             W = (PrimitiveStateVector){0.125, 0.0, 1.0};
    //         }
    //
    //         particles[i].U = prim_to_conserved(W, gamma);
    //     }
    //
    //     int success = update_lagrangian_particles(
    //         particles, particleCount, gamma, 0.2);
    //
    //     if (!success)
    //     {
    //         return 1;
    //     }
    //
    //     double totalMassBefore = 0.0;
    //     double totalMassAfter = 0.0;
    //
    //     for (int i = 0; i < particleCount; i++)
    //     {
    //         totalMassBefore +=
    //             particles[i].volume * particles[i].U.rho;
    //
    //         totalMassAfter +=
    //             particles[i].volume * particles[i].U.rho;
    //
    //         PrimitiveStateVector W =
    //             conserved_to_prim(particles[i].U, gamma);
    //
    //         printf("Particle %d: x = %.10lf, V = %.10lf, "
    //                "rho = %.10lf, u = %.10lf, p = %.10lf\n",
    //                i, particles[i].pos,
    //                particles[i].volume,
    //                W.rho, W.velocity, W.pressure);
    //     }
    //
    //     printf("Initial mass: %.10lf\n", totalMassBefore);
    //     printf("Updated mass: %.10lf\n", totalMassAfter);

    //**********************************************************|
    //          Particle testing    SOD                         |
    //**********************************************************|

    int particleCount = 1600;

    int totalSizeParticles =
        particleCount + 2 * NGHOST_PARTICLES;

    PrimitiveStateVector W1 = {1.0, 0.0, 1.0};
    PrimitiveStateVector W2 = {0.125, 0.0, 0.1};

    ConservedStateVector UL = prim_to_conserved(W1, gamma);
    ConservedStateVector UR = prim_to_conserved(W2, gamma);

    ParticleStruct *particles =
        malloc(totalSizeParticles * sizeof(ParticleStruct));

    if (particles == NULL)
    {
        return 1;
    }

    init_sod_particles_1d(
        particles, UL, UR, particleCount, 0.0, 1.0);

    printf("\nInitial conserved quantities:\n");
    compute_particle_totals(particles, totalSizeParticles, NGHOST_PARTICLES);

    int success = update_lagrangian_particles(particles, totalSizeParticles, gamma, 0.2, NGHOST_PARTICLES);

    if (!success)
    {
        free(particles);
        return 1;
    }

    printf("\nFinal conserved quantities:\n");
    compute_particle_totals(particles, totalSizeParticles, NGHOST_PARTICLES);

    // write_particles_to_csv(particles, totalSizeParticles, gamma, NGHOST_PARTICLES);
    //
    // plot1d_csv_sod("outputs/lagrangian_output.csv");

    free(particles);


    //**********************************************************|
    //          Particle testing    SHU OSHER                   |
    //**********************************************************|
    // int particleCount = 1600;
    // double t_final = 1.8;
    //
    // double dx = (x_max_shu - x_min_shu) / particleCount;
    //
    // PrimitiveStateVector W1 = {3.857143, 2.629369, 10.33333};
    // PrimitiveStateVector W2 = {1.0, 0.0, 1.0};
    //
    // ConservedStateVector UL = prim_to_conserved(W1, gamma);
    // ConservedStateVector UR = prim_to_conserved(W2, gamma);
    //
    // //extra particles needed bc of the mvmt
    // //of the LHS of the domain
    // double displacement = W1.velocity * t_final;
    //
    // int extraParticles = (int)ceil((displacement + 0.5) / dx);
    //
    // double x_min_extended = x_min_shu - extraParticles * dx;
    //
    // int physicalParticles = particleCount + extraParticles;
    //
    // int totalSizeParticles =physicalParticles + 2 * NGHOST_PARTICLES;
    //
    // ParticleStruct *particles =malloc(totalSizeParticles * sizeof(ParticleStruct));
    //
    // if (particles == NULL)
    // {
    //     return 1;
    // }
    //
    // init_shu_osher_particles_1d(particles, UL, UR, physicalParticles,
    //     x_min_extended, x_max_shu);
    //
    // int success = update_lagrangian_particles(particles, totalSizeParticles, gamma,
    //     t_final, NGHOST_PARTICLES);
    //
    // if (!success)
    // {
    //     free(particles);
    //     return 1;
    // }
    //
    // write_particles_to_csv(particles, totalSizeParticles, gamma, NGHOST_PARTICLES);
    //
    // plot1d_csv_shu("outputs/lagrangian_output.csv", particleCount, t_final);
    //
    // free(particles);
}
