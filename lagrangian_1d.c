#include "lagrangian_1d.h"
#include "shared_euler.h"
#include "array_handling.h"
#include "io.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <inttypes.h>

#define NGHOST_PARTICLES 4

#ifdef COUNT_WORK
static uint64_t rusanovFluxCount = 0;
static uint64_t conservedCandidateCount = 0;
static uint64_t volumeInteractionCount = 0;
static uint64_t kernelMomentCount = 0;
static uint64_t virtualMomentCount = 0;
#endif

//similar to euler set up for sod
void init_sod_particles_1d(ParticleStruct *P, ConservedStateVector UL, ConservedStateVector UR,
    int particleCount, double x_min, double x_max)
{
    double dx = (x_max - x_min) / particleCount;
    int totalSize = particleCount + 2 * NGHOST_PARTICLES;

    for (int i = 0; i < totalSize; i++)
    {
        //including ghost particle positions
        double xi = x_min +
            (i - NGHOST_PARTICLES + 0.5) * dx;

        P[i].pos = xi;
        P[i].volume = dx;
        if (xi < 0.5)
        {
            P[i].U = UL;
        }
        else
        {
            P[i].U = UR;
        }
    }
}

void init_shu_osher_particles_1d(ParticleStruct *P, ConservedStateVector UL, ConservedStateVector UR,
    int particleCount, double x_min, double x_max)
{
    double dx = (x_max - x_min) / particleCount;
    int totalSize = particleCount + 2 * NGHOST_PARTICLES;

    for (int i = 0; i < totalSize; i++)
    {
        double xi = x_min + (i-NGHOST_PARTICLES + 0.5) * dx;
        P[i].pos = xi;
        P[i].volume = dx;

        if (xi < -4.0)
        {
            P[i].U = UL;
        }
        else
        {
            UR.rho = 1.0 + 0.2 * sin(5.0 * xi);
            // UR.rho = 1.0;
            P[i].U = UR;
        }
    }
}

void initial_particle_system(ParticleStruct *U,int count,double x_min,double x_max)
{
    double dx = (x_max - x_min) / count;
    for (int i=0;i<count;i++)
    {
        U[i].pos = x_min + (i + 0.5)*dx;
        U[i].volume= dx;
    }
}

double wendland_c4_1d(double xi, double xj, double h)
{
    //normalized distance
    double q  = fabs(xi - xj)/h;
    if (q < 2 )
    {
        double kernel = 3/(4*h) * pow((1-q/2),5) * (2*q*q + 5.0/2.0 * q + 1);
        return kernel;
    }
    else
    {
        return 0;
    }



}

double wendland_c4_deriv_1d(double xi, double xj, double h)
{
    double r = xi - xj;
    double q = fabs(r)/h;

    // particle is outside the kernel support or the kernel
    // deriv is 0 at center also avoid div by 0
    if (q >= 2.0 || r == 0.0)
    {
        return 0.0;
    }
    double distance = r / fabs(r);

    double derivative = -21.0/(8.0*h*h)*(q*(2.0*q+1.0)*pow((1.0-q/2.0),4)* distance);
    return derivative;
}

//helper func for symmetric kernel gradient
double symmetric_kernel_gradient(ParticleStruct *P, int i, int j)
{
    double h = 2.0 * P[i].volume;
    double hj = 2.0 * P[j].volume;

    double dWi = wendland_c4_deriv_1d(P[i].pos, P[j].pos, h);
    double dWj = wendland_c4_deriv_1d(P[i].pos, P[j].pos, hj);

    return 0.5 * (dWi + dWj);
}


double compute_volume_RHS(ParticleStruct *P ,int i, int start, int end)
{
    double ui = P[i].U.momentum / P[i].U.rho;
    double Vi = P[i].volume;

    double h = 2 *Vi;

    double dVdt = 0.0;

    //now uses ordered pair particle search
    for (int j = start; j < end; j++)
    {
        if (i == j)
        {
            continue;
        }
        double distance = fabs(P[i].pos - P[j].pos);
        if (distance < 2*h)
        {
            double uj = P[j].U.momentum / P[j].U.rho;
            double Vj = P[j].volume;
            double dW = wendland_c4_deriv_1d(P[i].pos,P[j].pos,h);

            dVdt += (uj - ui) * dW * Vi * Vj;
            #ifdef COUNT_WORK
            volumeInteractionCount++;
            #endif
        }
    }
    return dVdt;
}

PhysicalFluxVector lagrangian_flux(ConservedStateVector U, double w, double gamma)
{
    PhysicalFluxVector F = physical_flux(U,gamma);
    PhysicalFluxVector H;

    H.mass_flux = F.mass_flux - w * U.rho;
    H.momentum_flux = F.momentum_flux - w * U.momentum;
    H.energy_flux = F.energy_flux - w * U.energy;

    return H;
}

PhysicalFluxVector lagrangian_rusanov_flux(ConservedStateVector UL, ConservedStateVector UR,
    double gamma,double w)
{
    PhysicalFluxVector HUL = lagrangian_flux(UL,w,gamma);
    PhysicalFluxVector HUR = lagrangian_flux(UR,w,gamma);
    PhysicalFluxVector G_HAT;

    double uL = UL.momentum / UL.rho;
    double uR = UR.momentum / UR.rho;

    //wavespeed relative to moving interface
    double rel_wavespeed_L = fabs(uL - w) + speed_sound(UL,gamma);
    double rel_wavespeed_R = fabs(uR - w) + speed_sound(UR,gamma);

    double a_max = fmax(rel_wavespeed_L,rel_wavespeed_R);

    G_HAT.momentum_flux = 0.5*(HUL.momentum_flux + HUR.momentum_flux)
                        - 0.5 *(a_max * (UR.momentum - UL.momentum));
    G_HAT.energy_flux = 0.5*(HUL.energy_flux + HUR.energy_flux)
                        - 0.5 *(a_max * (UR.energy - UL.energy));
    G_HAT.mass_flux = 0.5*(HUL.mass_flux + HUR.mass_flux)
                        - 0.5 *(a_max * (UR.rho - UL.rho));


    return G_HAT;
}

//helper guy
void reconstruct_particle_states(ParticleStruct *P, int i, int j, int count,double gamma,
    ConservedStateVector *UL,ConservedStateVector *UR)
{
    //determining which particle is on the left
    //and which is on the right
    if (P[i].pos < P[j].pos)
    {
        *UL = P[i].U;
        *UR = P[j].U;
    }
    else
    {
        *UL = P[j].U;
        *UR = P[i].U;
    }
}


ConservedStateVector compute_conserved_RHS(ParticleStruct *P, int i, int count, double gamma, int start, int end,const double *B)
{
    double ui = P[i].U.momentum / P[i].U.rho;
    double Vi = P[i].volume;
    double h = 2 * Vi;

    PhysicalFluxVector Hi = lagrangian_flux(P[i].U,ui,gamma);
    ConservedStateVector RHS = {0.0, 0.0, 0.0};

    //now uses order particle search instead of brute force
    for (int j = start; j < end; j++)
    {
        if (i == j)
        {
            continue;
        }

        #ifdef COUNT_WORK
        conservedCandidateCount++;
        #endif

        double distance = fabs(P[i].pos - P[j].pos);

        //potential fix for SPH shock propagation error... gonna avg the
        //two kernel gradients in hopes of achieving a symmetric kernel gradient
        double hj = 2.0 * P[j].volume;
        if (distance < 2.0 * fmax(h, hj))
        {
            double uj = P[j].U.momentum / P[j].U.rho;
            double Vj = P[j].volume;

            double wij = 0.5 * (ui + uj);

            //part of the fix for bad shock propagation, taking the avg
            // of both kernels to try and fix...
            //note now uses helper func
            double dW = symmetric_kernel_gradient(P, i, j);

            //Wang et al. eqn. 25 kernel gradient correction
            dW *= 0.5 * (B[i] + B[j]);

            ConservedStateVector UL, UR;

            //piecewise just for initial testing - MUSCL l8r ?
            reconstruct_particle_states(P, i, j, count, gamma, &UL, &UR);

            PhysicalFluxVector Gij = lagrangian_rusanov_flux(UL,UR,gamma,wij);

            #ifdef COUNT_WORK
            rusanovFluxCount++;
            #endif

            //inside portion of first summation in Gao eqn. 8  'weight' is everything except Gij-Hi
            double weight = -2.0 * dW * Vi * Vj;

            //Gij-Hi
            RHS.rho += weight * (Gij.mass_flux - Hi.mass_flux);
            RHS.energy += weight * (Gij.energy_flux - Hi.energy_flux);
            RHS.momentum += weight * (Gij.momentum_flux - Hi.momentum_flux);
        }
    }

    return RHS;
}


double compute_lagrangian_dt_CFL(ParticleStruct *P, int count, double gamma)
{
    double Vmin = P[0].volume;

    double umin = P[0].U.momentum / P[0].U.rho;
    double umax = umin;

    double cmax = speed_sound(P[0].U, gamma);

    for (int i = 1; i < count; i++)
    {
        double ui = P[i].U.momentum / P[i].U.rho;
        double ci = speed_sound(P[i].U,gamma);

        Vmin = fmin(Vmin,P[i].volume);
        umin = fmin(umin,ui);
        umax = fmax(umax,ui);
        cmax = fmax(cmax,ci);
    }
    double amax = cmax + 0.5 * (umax-umin);

    //using smalled Ccfl for testing
    double dt = 0.25 * (Vmin/amax);
    return dt;
}

//just an initial tester func for 1 time step returns 1 if passed 0 for fail
int lagrangian_euler_step(ParticleStruct *P, ParticleStruct *P_NEW,int count, double dt, double gamma,int ghostCount, double *B)
{

    double radius = compute_search_radius(P, count);

    //calculating correction factors before evaluating RHS
    int success = compute_kernel_correction_factors(P,count, ghostCount, radius, B);
    if (!success)
    {
        return 0;
    }


    for (int i = 0; i < count; i++)
    {
        //keeping ghost particle states unchanged
        //but now allowing positions to evolve since shu osher test has velocity
        if (i < ghostCount || i >= count - ghostCount)
        {
            P_NEW[i] = P[i];

            double ui = P[i].U.momentum / P[i].U.rho;

            P_NEW[i].pos = P[i].pos + dt * ui;

            continue;
        }

        double ui = P[i].U.momentum / P[i].U.rho;
        double Vi = P[i].volume;

        //finding the bounds of the neighborhood for particle i for
        //new ordered particle search
        int start, end;

        find_neighbor_bounds(P,i,count,radius,&start,&end);

        //both now use new ordered particle search
        double dVdt = compute_volume_RHS(P,i,start,end);
        ConservedStateVector RHS = compute_conserved_RHS(P,i,count,gamma,start,end, B);

        P_NEW[i].pos = P[i].pos + dt * ui;
        P_NEW[i].volume = Vi + dt * dVdt;

        double Vnew = P_NEW[i].volume;

        //making sure particle volume is valid
        if (!isfinite(Vnew) || Vnew <= 0.0)
        {
            return 0;
        }

        //evolving all the stuff
        P_NEW[i].U.rho = (Vi * P[i].U.rho + dt * RHS.rho) / Vnew;
        P_NEW[i].U.energy = (Vi * P[i].U.energy + dt * RHS.energy) / Vnew;
        P_NEW[i].U.momentum = (Vi * P[i].U.momentum + dt * RHS.momentum) / Vnew;

        PrimitiveStateVector W = conserved_to_prim(P_NEW[i].U, gamma);

        //checking for nonphysical states
        if (!isfinite(W.rho) || W.rho <= 0.0 || !isfinite(W.velocity) || !isfinite(W.pressure) || W.pressure <= 0.0)
        {
            return 0;
        }
    }


    return 1;
}


int update_lagrangian_particles(ParticleStruct *P, int count,double gamma, double t_final,int ghostCount)
{

    double t = 0.0;
    int stepCount = 0;

    ParticleStruct *P_NEW = malloc(count * sizeof(ParticleStruct));
    double *B = malloc(count * sizeof(double));

    if (P_NEW == NULL || B == NULL)
    {
        free(P_NEW);
        free(B);
        return 0;
    }

    #ifdef COUNT_WORK
    rusanovFluxCount = 0;
    conservedCandidateCount = 0;
    volumeInteractionCount = 0;
    kernelMomentCount = 0;
    virtualMomentCount = 0;
    #endif

    double startTime = wall_time();
    while (t < t_final)
    {
        double dt = compute_lagrangian_dt_CFL(P,count,gamma);

        if (t + dt > t_final)
        {
            dt = t_final - t;
        }
        if (!isfinite(dt) || dt <= 0.0 || t + dt <= t)
        {
            printf("Invalid timestep\n");
            free(P_NEW);
            free(B);
            return 0;
        }

        int success = lagrangian_euler_step(P, P_NEW, count, dt, gamma, ghostCount, B);

        if (!success)
        {
            printf("Invalid particle state at t = %lf\n", t);
            free(P_NEW);
            free(B);
            return 0;
        }
        //copy updated particle states into P
        for (int i = 0; i < count; i++)
        {
            P[i] = P_NEW[i];
        }

        t += dt;
        stepCount++;
    }
    double endTime = wall_time();
    double runtime = endTime - startTime;

    printf("Physical particles = %d, Total particles = %d, " "Timesteps = %d, Final time = %.15e\n",
           count - 2 * ghostCount, count, stepCount, t);

    printf("Runtime = %.9lf seconds\n", runtime);

    //calculating peak solver heap memory
    size_t particleMemory = 2 * count * sizeof(ParticleStruct);
    size_t correctionMemory = count * sizeof(double);
    size_t totalMemory = particleMemory + correctionMemory;

    printf("Solver heap memory = %zu bytes\n", totalMemory);

    #ifdef COUNT_WORK
    printf("Rusanov flux evaluations = %" PRIu64 "\n",rusanovFluxCount);
    printf("Conserved candidate count = %" PRIu64 "\n",conservedCandidateCount);
    printf("Volume interaction count = %" PRIu64 "\n",volumeInteractionCount);
    printf("Kernel moment count = %" PRIu64 "\n",kernelMomentCount);
    printf("Virtual moment count = %" PRIu64 "\n",virtualMomentCount);
    #endif

    free(P_NEW);
    free(B);

    return 1;
}

//using this for conservation diagnostics
void compute_particle_totals(ParticleStruct *P, int count, int ghostCount)
{
    double mass = 0.0;
    double momentum = 0.0;
    double energy = 0.0;
    double volume = 0.0;

    for (int i = ghostCount; i < count - ghostCount; i++)
    {
        mass += P[i].volume * P[i].U.rho;

        momentum += P[i].volume * P[i].U.momentum;

        energy += P[i].volume * P[i].U.energy;

        volume += P[i].volume;
    }

    // printf("Total mass: %.10lf\n", mass);
    // printf("Total momentum: %.10lf\n", momentum);
    // printf("Total energy: %.10lf\n", energy);
    // printf("Total volume: %.10lf\n", volume);
}

//used for determining max search radius for new neighborhood search (ordered particle search)
// &  checks that particles are still spatially ordered
double compute_search_radius(ParticleStruct *P, int count)
{
    double Vmax = P[0].volume;

    for (int i = 1; i < count; i++)
    {
        //checking whether particles have crossed
        if (P[i].pos < P[i-1].pos)
        {
            printf("Warning: Particle ordering violated at i = %d\n", i);
            return -1.0;
        }

        Vmax = fmax(Vmax, P[i].volume);
    }

    return 4.0 * Vmax;
}

//determines the bounds of the candidate neighborhood for particle i
void find_neighbor_bounds(ParticleStruct *P, int i, int count, double radius, int *start, int *end)
{
    //if particles are unordered use brute force
    if (radius < 0.0)
    {
        *start = 0;
        *end = count;
        return;
    }

    int left = i;
    int right = i;

    //searching for neighbors to the left
    for (int j = i - 1; j >= 0; j--)
    {
        double distance = fabs(P[i].pos - P[j].pos);

        if (distance >= radius)
        {
            break;
        }

        left = j;
    }

    //searching for neighbors to the right
    for (int j = i + 1; j < count; j++)
    {
        double distance = fabs(P[i].pos - P[j].pos);

        if (distance >= radius)
        {
            break;
        }

        right = j;
    }

    *start = left;
    *end = right + 1;
}

//for diagnosing the shock prop issue
double compute_gradient_sum(ParticleStruct *P, int i, int start, int end, const double *B)
{
    double gradientSum = 0.0;
    double h = 2.0 * P[i].volume;

    for (int j = start; j < end; j++)
    {
        if (i == j)
        {
            continue;
        }

        double hj = 2.0 * P[j].volume;
        double distance = fabs(P[i].pos - P[j].pos);

        if (distance < 2.0 * fmax(h, hj))
        {
            //now uses helper func
            double dW = symmetric_kernel_gradient(P, i, j);
            //applying Wang correction if B is provided
            if (B != NULL)
            {
                dW *= 0.5 * (B[i] + B[j]);
            }

            gradientSum += P[j].volume * dW;
        }
    }

    return gradientSum;
}

double compute_kernel_moment(ParticleStruct *P, int i, int start, int end)
{
    double kernel_moment = 0.0;
    double h = 2.0 * P[i].volume;

    for (int j = start; j < end; j++)
    {
        if (i == j)
        {
            continue;
        }

        double hj = 2.0 * P[j].volume;
        double distance = fabs(P[i].pos - P[j].pos);
        double subtracted_pos = P[j].pos - P[i].pos;

        if (distance < 2.0 * fmax(h, hj))
        {
            //now uses helper func
            double dW = symmetric_kernel_gradient(P, i, j);
            kernel_moment += subtracted_pos * P[j].volume * dW;

            #ifdef COUNT_WORK
            kernelMomentCount++;
            #endif
        }
    }

    return kernel_moment;
}

//extending uniform boundary particle distribution to account for missing contributions
//because of the additional difficulty near outer ghost particles because of the
//truncated kernel support
double compute_virtual_moment(ParticleStruct *P, int i, int edge, int direction)
{
    double virtual_moment = 0.0;

    double Vi = P[i].volume;
    double Vj = P[edge].volume;

    double h = 2.0 * Vi;
    double hj = 2.0 * Vj;

    for (int k = 1; ; k++)
    {
        double xj = P[edge].pos + direction * k * Vj;
        double distance = fabs(P[i].pos - xj);

        if (distance >= 2.0 * fmax(h, hj))
        {
            break;
        }

        #ifdef COUNT_WORK
        virtualMomentCount++;
        #endif

        double dWi = wendland_c4_deriv_1d(P[i].pos, xj, h);
        double dWj = wendland_c4_deriv_1d(P[i].pos, xj, hj);

        double dW = 0.5 * (dWi + dWj);

        virtual_moment += (xj - P[i].pos) * Vj * dW;
    }
    return virtual_moment;
}

int compute_kernel_correction_factors(ParticleStruct *P,int count, int ghostCount,
    double radius, double *B)
{
    //makin sure particles are still ordered
    if (!isfinite(radius) || radius <= 0.0)
    {
        return 0;
    }

    //need to loop through all particles including ghosts
    for (int i = 0; i < count; i++)
    {
        int start, end;
        find_neighbor_bounds(P, i, count, radius, &start, &end);

        //calculating existing & virtual kernel moments
        double Mi = compute_kernel_moment(P, i, start, end);

        double Mleft = compute_virtual_moment(P, i, 0, -1);
        double Mright = compute_virtual_moment(P, i, count - 1, 1);

        double Mtotal = Mi + Mleft + Mright;

        // physical particles need to have full kernel support
        if (i >= ghostCount && i < count - ghostCount)
        {
            if (fabs(Mleft) + fabs(Mright) > 1e-12)
            {
                printf("Insufficient ghost coverage at i = %d\n", i);
                return 0;
            }
        }

        //avoiding invalid or near zero kernel moments
        if (!isfinite(Mtotal) || Mtotal <= 1e-12)
        {
            printf("Invalid kernel moment at i = %d\n", i);
            return 0;
        }

        //Wang et al. eqn. 24 in 1D
        B[i] = 1.0 / Mtotal;
    }
    return 1;
}