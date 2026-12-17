#ifndef LAGRANGIAN_1D_H
#define LAGRANGIAN_1D_H
#include "shared_euler.h"
#define NGHOST_PARTICLES 4

void initial_particle_system(ParticleStruct *U,int count,double x_min,double x_max);

double wendland_c4_1d(double xi, double xj, double h);

double wendland_c4_deriv_1d(double xi, double xj, double h);

double symmetric_kernel_gradient(ParticleStruct *P, int i, int j);

double compute_volume_RHS(ParticleStruct *P ,int i, int start, int end);

PhysicalFluxVector lagrangian_flux(ConservedStateVector U, double w, double gamma);

PhysicalFluxVector lagrangian_rusanov_flux(ConservedStateVector UL, ConservedStateVector UR,
    double gamma, double w);

void reconstruct_particle_states(ParticleStruct *P, int i, int j, int count,double gamma,
    ConservedStateVector *UL,ConservedStateVector *UR);

//now with new correction factor array
ConservedStateVector compute_conserved_RHS(ParticleStruct *P,
    int i, int count, double gamma, int start, int end,const double *B);

double compute_lagrangian_dt_CFL(ParticleStruct *P, int count, double gamma);

//just an initial tester func for 1 time step
int lagrangian_euler_step(ParticleStruct *P, ParticleStruct *P_NEW,
    int count, double dt, double gamma, int ghostCount, double *B);

int update_lagrangian_particles(ParticleStruct *P, int count,double gamma, double t_final,int ghostCount);

void init_sod_particles_1d(ParticleStruct *P, ConservedStateVector UL, ConservedStateVector UR,
    int particleCount, double x_min, double x_max);

void init_shu_osher_particles_1d(ParticleStruct *P, ConservedStateVector UL, ConservedStateVector UR,
    int particleCount, double x_min, double x_max);

void compute_particle_totals(ParticleStruct *P, int count, int ghostCount);

double compute_search_radius(ParticleStruct *P, int count);

void find_neighbor_bounds(ParticleStruct *P, int i, int count, double radius, int *start, int *end);

double compute_gradient_sum(ParticleStruct *P, int i, int start, int end, const double *B);

double compute_kernel_moment(ParticleStruct *P, int i, int start, int end);

double compute_virtual_moment(ParticleStruct *P, int i, int edge, int direction);

int compute_kernel_correction_factors(ParticleStruct *P,int count, int ghostCount,
    double radius, double *B);
#endif