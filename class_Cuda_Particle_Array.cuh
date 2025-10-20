// Cparticle Class Declaration
// Cparticle class contains particle information.
#ifndef max
#define max(a,b) (((a)>(b))?(a):(b))
#endif

#ifndef min
#define min(a,b) (((a)<(b))?(a):(b))
#endif
////////////////////////////////////////////////////////////////////////
typedef struct particles_array_1{
	int_t i_type;													// Inner or Outer
	uint_t buffer_type;											// buffer_type (0: active , 1: inlet, 2: outlet)
	uint_t p_type;													// particle type: FLUID or BOUNDARY
	uint_t ct_boundary;												// const temperatrue particle index (const temp particle :1 / else : 0)

	Real x,y,z;															// (Predicted) positions [m] ( Predictor_Corrector : Predicted position / Euler : Real Position )
	Real ux,uy,uz;													// (Predicted) velocity [m/s] ( Predictor_Corrector : Predicted velocity / Euler : Real Velocity )
	Real m;																	// mass [kg]
	Real h;																	// kernel distance
	Real temp;															// temperature [K]
	Real pres;															// pressure [Pa]
	//Real pres_ave;													// averaged pressure
	Real rho;																// density [kg/m3]	( Predictor_Corrector : Predicted density / Euler : Real density )

	Real flt_s;															// Shepard filter
	Real w_dx;															// w(dx) for particle shifting
	Real enthalpy;
	Real concn;
	Real sigma;

	Real grad_rhox,grad_rhoy,grad_rhoz;				// density gradient - only mass kernel using

	// turbulence (by esk)
	Real k_turb, e_turb;												// turbulence kinetic energy,dissipation rate --> check unit
	Real fx_cylinder, fy_cylinder;

	Real uxr, uyr, uzr;
	Real xwind, ywind, zwind;
	Real kver, khor;
	Real sigu, sigv, sigw, dsigw;
	Real disp_rho, disp_drho;

	Real yplus;
	Real Tscale;
	Real Sigvel;
	unsigned long long seed;
	// Real dx_pst, dy_pst, dz_pst; 						// particle shifting displacement

	// Real nx_s,ny_s,nz_s;									// surface normal vector --> not used
}part1;
////////////////////////////////////////////////////////////////////////
typedef struct particles_array_2{
	Real rho_ref;

	//// turbulence (by esk)
	Real SR;																	// strain rate (2S:S)

	Real x0,y0,z0;													// Initial positions [m]
	Real ux0,uy0,uz0;												// Initial velocity [m/s]
	Real rho0;															// Initial density [kg/m3]
	Real drho0;														// Error compensation: divergence error
	Real sigma0;
	// psh: concentration diffusion
	Real concn0;														// concentration
	Real enthalpy0;													// enthalpy [J/kg]

	Real uxr0,uyr0,uzr0;
}part2;
////////////////////////////////////////////////////////////////////////
typedef struct particles_array_3{
	Real drho;															// Time Derivative of density [kg/m3 s]
	Real dconcn;														// concentration time derivative
	Real denthalpy;
	Real ftotalx,ftotaly,ftotalz;						// total force [m/s2]
	Real ftotal;

	// turbulence (by esk)
	Real vis_t;																// turbulence viscosity
	Real Sxx,Sxy,Sxz,Syy,Syz,Szz;							// strain tensor... for SPH model
	Real dk_turb,de_turb;											// turbulence kinetic energy,dissipation rate --> check unit

	Real lbl_surf;													// surface label
	Real cc;																// color code

	Real Cm[Correction_Matrix_Size][Correction_Matrix_Size];
	// Real inv_cm_xx,inv_cm_yy,inv_cm_zz;
	// Real inv_cm_xy,inv_cm_yz,inv_cm_zx;

	Real nx,ny,nz;														// color code gradient for surface tension force (2016.09.02 jyb)
	Real nx_c,ny_c,nz_c;											// color code gradient for surface tension force (2016.09.02 jyb)
	Real nmag;																// 2017.04.20 jyb
	Real nmag_c;															// 2017.04.20 jyb
	/*
	// psh:: ISPH info
	Real fpx,fpy,fpz;													// pressure force [m/s2]
	Real x_adv,y_adv,z_adv;										// predicted position by advection forces
	Real rho_err;															// difference between predicted density and reference density
	Real stiffness;														// stiffness parameter
	//----------------------------------------

	uint_t hf_boundary;											// heat flux particle index for heat transfer (heat flux particle : 1 / else : 0)
	Real cm_d; 															//--- not use
	Real p001;															// extra data	//--- not use
	Real curv; 															//--- not use
	Real num_density;												// particle number density [1/m3] //--- not use

	Real nd_ref;
	Real cm_xx,cm_yy,cm_zz;
	Real cm_xy,cm_yz,cm_zx;
	//*/


}part3;
///////////////////////////////////////////////////////////////////////////
typedef struct p2p_particles_array_3{
	Real drho;															// Time Derivative of density [kg/m3 s]
	Real dconcn;														// concentration time derivative
	Real denthalpy;
	Real ftotalx,ftotaly,ftotalz;						// total force [m/s2]
	Real ftotal;
}p2p_part3;


///////////////////////////////////////////////////////////////////////////

typedef struct wind_component_surface_gfs {
	float PRSS, MSLE, UMOF, VMOF;
	float TPP6, SHTF, DSWF, SPH2;
	float U10M, V10M;
	float T02M, TCLD, PBLH, LHTF;
	float USTR, RGHS, PTRO, SHGT;

	//float RGHS, PBLH;

}windsf_gfs;

typedef struct wind_component_above_gfs {
	//float RELH, TEMP;
	float RELH, TEMP, PRES;
	float UWND, VWND, WWND;
	float RICHARDSON_NUMBER;
	float STABILITY_PARAMETER;
	float PHIM, PHIH;
	float FRICTION_VELOCITY;
	float KVER, KHOR;
}windab_gfs;

typedef struct wind_component_surface_gdas {
	float PRSS, MSLP, UMOF, VMOF;
	float TPP6, SHTF, DSWF, RH2M;
	float U10M, V10M;
	float T02M, TCLD, PBLH, LHTF;
	float CAPE, CINH, LISD, LIB4, CPPA, SOLM, CSNO, CICE, CFZR, CRAI, TMPS;
	float LCLD, MCLD, HCLD, SHGT;
	float RICHARDSON_NUMBER;
	float rho;
	float FRICTION_VELOCITY;

	//float PBLH;

}windsf_gdas;

typedef struct wind_component_above_gdas {
	float RELH;
	float TEMP, HGTS;
	float UWND, VWND, WWND;
	float STABILITY_PARAMETER;
	float PHIM, PHIH;
	float FRICTION_VELOCITY;
	float KVER, KHOR;
	float SIGU, SIGV, SIGW, DSIGW;
	float rho, drho;
}windab_gdas;

typedef struct mesh_array{
	Real x, y, z;
	Real partnum;
	int_t idx;
}mesh;

typedef struct cfd_data_2d{
	Real x, y, z;
	Real conc;
	Real e_turb, k_turb;
	Real u, v, w;
	Real yplus;
}cfd_data_2d;

typedef struct cfd_mesh{
	Real conc;
	Real e_turb, k_turb;
	Real u, v, w;
	Real yplus;
	int_t n;
}cfd_mesh;