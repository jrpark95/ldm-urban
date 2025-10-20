#define GSIZE (2*PI*6378135)/360

#define MINX 30
#define MAXX 45
#define MINY 125
#define MAXY 165
#define XCEN 37.5
#define YCEN 127.0
#define SIZ 0.01
#define BUF 0.03

#define OBSTACLE 1

////////////////////////////////////////////////////////////////////////
__global__ void KERNEL_clc_predictor(Real tdt,Real ttime,part1*P1,part2*P2,part3*P3)
{
	int_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type==3) return;

	int_t p_typei;
	Real tx0,ty0,tz0,txp,typ,tzp;
	Real tux0,tuy0,tuz0,tuxp,tuyp,tuzp;
	Real tdux_dt0,tduy_dt0,tduz_dt0;
	Real t_dt;

	int_t buffer_type=P1[i].buffer_type;

	t_dt=tdt;
	p_typei=P1[i].p_type;

	if(p_typei==MOVING){
		P2[i].x0=P1[i].x;
		P2[i].y0=P1[i].y;
		P2[i].z0=P1[i].z;

		// P1[i].ux=-0.06*PI*sin(ttime*PI);
		P1[i].ux=0.0;
		P1[i].uy=0.0;
		P1[i].uz=0.0;
		P2[i].ux0=0.0;
		P2[i].uy0=0.0;
		P2[i].uz0=0.0;

	}else{
		tx0=P1[i].x;															// initial x-directional position
		ty0=P1[i].y;															// initial y-directional position
		tz0=P1[i].z;															// initial z-directional position
		if(p_typei>0){
			tux0=P1[i].ux;													// initial x-directional velocity
			tuy0=P1[i].uy;													// initial y-directional velocity
			tuz0=P1[i].uz;													// initial z-directional velocity

			tdux_dt0=P3[i].ftotalx*(buffer_type==0);									// initial x-directional acceleration
			tduy_dt0=P3[i].ftotaly*(buffer_type==0);									// initial y-directional acceleration
			tduz_dt0=P3[i].ftotalz*(buffer_type==0);									// initial z-directional acceleration

			txp=tx0+tux0*(t_dt*0.5);									// Predict x-directional position (ux0 : velocity of before time step)
			typ=ty0+tuy0*(t_dt*0.5);									// Predict y-directional position (uy0 : velocity of before time step)
			tzp=tz0+tuz0*(t_dt*0.5);									// Predict z-directional position (ux0 : velocity of before time step)

			tuxp=tux0+tdux_dt0*(t_dt*0.5);						// Predict x-directional velocity (dux_dt0 : acceleration of before time step)
			tuyp=tuy0+tduy_dt0*(t_dt*0.5);						// Predict y-directional velocity (duy_dt0 : acceleration of before time step)
			tuzp=tuz0+tduz_dt0*(t_dt*0.5);						// Predict z-directional velocity (duz_dt0 : acceleration of before time step)

		}else{
			txp=tx0;typ=ty0;tzp=tz0;
			tuxp=P1[i].ux;
			tuyp=P1[i].uy;
			tuzp=P1[i].uz;
		}

		P1[i].x=txp;															// Update particle data by predicted x-directional position
		P1[i].y=typ;															// Update particle data by predicted y-directional position
		P1[i].z=tzp;															// Update particle data by predicted z-directional position
		P1[i].ux=tuxp;														// Update particle data by predicted x-directional velocity
		P1[i].uy=tuyp;														// Update particle data by predicted y-directional velocity
		P1[i].uz=tuzp;														// Update particle data by predicted z-directional velocity

		P2[i].x0=tx0;															// update x-directional position
		P2[i].y0=ty0;															// update y-directional position
		P2[i].z0=tz0;															// update z-directional position
		P2[i].ux0=tux0;														// update x-directional velocity
		P2[i].uy0=tuy0;														// update y-directional velocity
		P2[i].uz0=tuz0;														// update z-directional velocity
	}

	// predict density - KERNEL_clc_predictor_continuity(drho_dt0 : time derivatve of density of before time step)
	if(k_rho_type==Continuity){
		Real trho=P1[i].rho;
		P2[i].rho0=trho;
		P1[i].rho=trho+P3[i].drho*(t_dt*0.5);
	}

	// // KERNEL_clc_reference_density
	// P2[i].rho_ref=P1[i].m/pow(P1[i].h/1.5,k_dim);
	//----------------------------------------------------
	// KERNEL_clc_predictor_enthalpy - Update particle data by predicted density
	if(k_con_solve==1){
		Real tenthalpyp=P1[i].enthalpy;
		P2[i].enthalpy0=tenthalpyp;
		//
		tenthalpyp+=P3[i].denthalpy*(t_dt*0.5);
		P1[i].enthalpy=tenthalpyp;
		P1[i].temp=htoT(tenthalpyp,p_typei);
	}

	// KERNEL_clc_predictor_concn - Predict concentration (dconcn_dt0 : time derivatve of density of before time step)
	// Update particle data by predicted concentration
	if(k_concn_solve==1){
		Real tconcn=P1[i].concn;
		P2[i].concn0=tconcn;
		P1[i].concn=tconcn+P3[i].dconcn*(t_dt*0.5);
	}

}
////////////////////////////////////////////////////////////////////////
// Eulerian time integration function
__global__ void KERNEL_clc_euler_update(int_t inout,const Real tdt,part1*P1,part1*TP1,part2*P2,part3*P3)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type!=inout) return;

	Real tux,tuy,tuz;													// velocity
	Real tx,ty,tz;														// position
	Real dux_dt,duy_dt,duz_dt;								// accleration (time derivative of velocity)
	Real t_dt=tdt;

	int_t p_type_i=P1[i].p_type;

	tx=P1[i].x;															// x-directional initial position
	ty=P1[i].y;															// y-directional initial position
	tz=P1[i].z;															// z-directional initial position

	if(p_type_i>0){
		tux=P1[i].ux;													// x-directinoal initial velocity
		tuy=P1[i].uy;													// y-directinoal initial velocity
		tuz=P1[i].uz;													// z-directional initial velocity

		dux_dt=P3[i].ftotalx;									// x-directional acceleration
		duy_dt=P3[i].ftotaly;									// y-directional acceleration
		duz_dt=P3[i].ftotalz;									// z-directional acceleration
	}else{
		tux=tuy=tuz=0.0;
		dux_dt=duy_dt=duz_dt=0.0;
	}

	tx+=tux*t_dt;															// calculate x-directional position
	ty+=tuy*t_dt;															// calculate y-directional position
	tz+=tuz*t_dt;															// calculate z-directional position

	tux+=dux_dt*t_dt;													// calculate x-directional velocity
	tuy+=duy_dt*t_dt;													// calculate y-directional velocity
	tuz+=duz_dt*t_dt;													// calculate z-directional velocity

	TP1[i].x=tx;															// update x-directional position
	TP1[i].y=ty;															// update y-directional position
	TP1[i].z=tz;															// update z-directional position
	if((tux*tux+tuy*tuy+tuz*tuz)<k_u_limit*k_u_limit){
		TP1[i].ux=tux;													// update x-directional velocity
		TP1[i].uy=tuy;													// update y-directional velocity
		TP1[i].uz=tuz;													// update z-directional velocity
	}

	//KERNEL_clc_precor_update_continuity ---------------------
	if(k_rho_type==Continuity){TP1[i].rho=P2[i].rho0+P3[i].drho*(t_dt*0.5);}
	else TP1[i].rho=P1[i].rho;

	TP1[i].pres=P1[i].pres;
	TP1[i].flt_s=P1[i].flt_s;

	TP1[i].m=P1[i].m;
	TP1[i].h=P1[i].h;
	TP1[i].temp=P1[i].temp;
	TP1[i].grad_rhox=P1[i].grad_rhox;
	TP1[i].grad_rhoy=P1[i].grad_rhoy;
	TP1[i].grad_rhoz=P1[i].grad_rhoz;
	TP1[i].k_turb=P1[i].k_turb;
	TP1[i].e_turb=P1[i].e_turb;
}
////////////////////////////////////////////////////////////////////////
// corrector step for Predictor-Corrector time integration
__global__ void KERNEL_time_update(int_t inout,const Real tdt,part1*P1,part1*TP1,part2*P2,part3*P3)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type!=inout) return;

	Real tx0,ty0,tz0,xc,yc,zc;									// position
	Real tux0,tuy0,tuz0,uxc,uyc,uzc;						// velocity
	Real tux,tuy,tuz;														// velocity
	Real dux_dt,duy_dt,duz_dt;									// accleration (time derivative of velocity)
	Real t_dt=tdt;

	int_t p_type_i=P1[i].p_type;

	if(p_type_i==MOVING){
		tx0=P2[i].x0;														// x-directional initial position
		ty0=P2[i].y0;														// x-directional initial position
		tz0=P2[i].z0;														// x-directional initial position
		tux=P1[i].ux;
		tuy=P1[i].uy;
		tuz=P1[i].uz;

		// xc=tx0+tux*(t_dt);												// correct x-directional position
		// yc=ty0+tuy*(t_dt);												// correct Y-directional position
		// zc=tz0+tuz*(t_dt);												// correct Z-directional position

		TP1[i].x=tx0;															// update x-directional position
		TP1[i].y=ty0;															// update y-directional position
		TP1[i].z=tz0;															// update z-directional position
	}else{
		tx0=P2[i].x0;														// x-directional initial position
		ty0=P2[i].y0;														// x-directional initial position
		tz0=P2[i].z0;														// x-directional initial position
		if(p_type_i>0){
			tux0=P2[i].ux0*(p_type_i>0);						// x-directional initial velocity
			tuy0=P2[i].uy0*(p_type_i>0);						// y-directional initial velocity
			tuz0=P2[i].uz0*(p_type_i>0);						// z-directional initial velocity

			dux_dt=P3[i].ftotalx*(p_type_i>0);			// x-directional acceleration
			duy_dt=P3[i].ftotaly*(p_type_i>0);			// y-directional acceleration
			duz_dt=P3[i].ftotalz*(p_type_i>0);			// z-directional acceleration
		}else{
			tux0=tuy0=tuz0=0.0;
			dux_dt=duy_dt=duz_dt=0.0;
		}

		uxc=tux0+dux_dt*(t_dt);										// correct x-directional velocity
		uyc=tuy0+duy_dt*(t_dt);										// correct y-directional velocity
		uzc=tuz0+duz_dt*(t_dt);										// correct z-directional velocity

		if((uxc*uxc+uyc*uyc+uzc*uzc)>=k_u_limit*k_u_limit){
			uxc=tux0;
			uyc=tuy0;
			uzc=tuz0;
		}
		xc=tx0+uxc*(t_dt);												// correct x-directional position
		yc=ty0+uyc*(t_dt);												// correct Y-directional position
		zc=tz0+uzc*(t_dt);												// correct Z-directional position

		if(!k_xsph_solve){
				TP1[i].x=xc;															// update x-directional position
				TP1[i].y=yc;															// update y-directional position
				TP1[i].z=zc;															// update z-directional position
		}

		TP1[i].ux=uxc;														// update x-directional velocity
		TP1[i].uy=uyc;														// update y-directional velocity
		TP1[i].uz=uzc;														// update z-directional velocity
	}

	//KERNEL_clc_precor_update_continuity ---------------------
	if(k_rho_type==Continuity) TP1[i].rho=P2[i].rho0+P3[i].drho*t_dt;
	else TP1[i].rho=P1[i].rho;

	//update_properties_enthalpy-------------------------------
	if(k_con_solve==1) TP1[i].enthalpy=P2[i].enthalpy0+P3[i].denthalpy*t_dt;
	else TP1[i].enthalpy=P1[i].enthalpy;

	//update_properties_concn----------------------------------
	if(k_concn_solve==1) TP1[i].concn=P2[i].concn0+P3[i].dconcn*t_dt;
	else TP1[i].concn=P1[i].concn;

	TP1[i].pres=P1[i].pres;
	TP1[i].flt_s=P1[i].flt_s;

	TP1[i].m=P1[i].m;
	TP1[i].h=P1[i].h;
	TP1[i].temp=P1[i].temp;
	TP1[i].grad_rhox=P1[i].grad_rhox;
	TP1[i].grad_rhoy=P1[i].grad_rhoy;
	TP1[i].grad_rhoz=P1[i].grad_rhoz;
	TP1[i].k_turb=P1[i].k_turb;
	TP1[i].e_turb=P1[i].e_turb;
}
////////////////////////////////////////////////////////////////////////
// corrector step for Predictor-Corrector time integration
__global__ void KERNEL_time_update_single(const Real tdt,part1*P1,part1*TP1,part2*P2,part3*P3)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	// if(i>=k_num_part2) return;
	// if(P1[i].i_type!=inout) return;


	if(i>=k_num_part2) return;
	if(P1[i].i_type==3) return;

	Real tx0,ty0,tz0,xc,yc,zc;									// position
	Real tux0,tuy0,tuz0,uxc,uyc,uzc;						// velocity
	Real tux,tuy,tuz;														// velocity
	Real dux_dt,duy_dt,duz_dt;									// accleration (time derivative of velocity)
	Real t_dt=tdt;

	int_t buffer_type=P1[i].buffer_type;
	int_t p_type_i=P1[i].p_type;

	if(p_type_i==MOVING){
		tx0=P2[i].x0;														// x-directional initial position
		ty0=P2[i].y0;														// x-directional initial position
		tz0=P2[i].z0;														// x-directional initial position
		tux=P1[i].ux;
		tuy=P1[i].uy;
		tuz=P1[i].uz;

		xc=tx0+tux*(t_dt);												// correct x-directional position
		yc=ty0+tuy*(t_dt);												// correct Y-directional position
		zc=tz0+tuz*(t_dt);												// correct Z-directional position

		TP1[i].x=xc;															// update x-directional position
		TP1[i].y=yc;															// update y-directional position
		TP1[i].z=zc;															// update z-directional position
	}else{
		tx0=P2[i].x0;														// x-directional initial position
		ty0=P2[i].y0;														// x-directional initial position
		tz0=P2[i].z0;														// x-directional initial position
		if(p_type_i>0 && buffer_type==0){
			tux0=P2[i].ux0;						// x-directional initial velocity
			tuy0=P2[i].uy0;						// y-directional initial velocity
			tuz0=P2[i].uz0;						// z-directional initial velocity

			dux_dt=P3[i].ftotalx*(buffer_type==0);			// x-directional acceleration
			duy_dt=P3[i].ftotaly*(buffer_type==0);			// y-directional acceleration
			duz_dt=P3[i].ftotalz*(buffer_type==0);			// z-directional acceleration
		}else{
			tux0=P1[i].ux;
			tuy0=P1[i].uy;
			tuz0=P1[i].uz;
			dux_dt=duy_dt=duz_dt=0.0;
		}

		uxc=tux0+dux_dt*(t_dt);										// correct x-directional velocity
		uyc=tuy0+duy_dt*(t_dt);										// correct y-directional velocity
		uzc=tuz0+duz_dt*(t_dt);										// correct z-directional velocity

		if((uxc*uxc+uyc*uyc+uzc*uzc)>=k_u_limit*k_u_limit){
			uxc=tux0;
			uyc=tuy0;
			uzc=tuz0;
		}
		xc=tx0+uxc*(t_dt)*(p_type_i>0);												// correct x-directional position
		yc=ty0+uyc*(t_dt)*(p_type_i>0);												// correct Y-directional position
		zc=tz0+uzc*(t_dt)*(p_type_i>0);												// correct Z-directional position

		if(!k_xsph_solve){
			TP1[i].x=xc;															// update x-directional position
			TP1[i].y=yc;															// update y-directional position
			TP1[i].z=zc;															// update z-directional position
		}

		TP1[i].ux=uxc;														// update x-directional velocity
		TP1[i].uy=uyc;														// update y-directional velocity
		TP1[i].uz=uzc;														// update z-directional velocity
	}

	//KERNEL_clc_precor_update_continuity ---------------------
	if(k_rho_type==Continuity) TP1[i].rho=P2[i].rho0+P3[i].drho*t_dt;
	else TP1[i].rho=P1[i].rho;

	//update_properties_enthalpy-------------------------------
	if(k_con_solve==1) TP1[i].enthalpy=P2[i].enthalpy0+P3[i].denthalpy*t_dt;
	else TP1[i].enthalpy=P1[i].enthalpy;

	//update_properties_concn----------------------------------
	if(k_concn_solve==1) TP1[i].concn=P2[i].concn0+P3[i].dconcn*t_dt;
	else TP1[i].concn=P1[i].concn;

	TP1[i].pres=P1[i].pres;
	TP1[i].flt_s=P1[i].flt_s;

	TP1[i].m=P1[i].m;
	TP1[i].h=P1[i].h;
	TP1[i].temp=P1[i].temp;
	TP1[i].grad_rhox=P1[i].grad_rhox;
	TP1[i].grad_rhoy=P1[i].grad_rhoy;
	TP1[i].grad_rhoz=P1[i].grad_rhoz;
	TP1[i].k_turb=P1[i].k_turb;
	TP1[i].e_turb=P1[i].e_turb;
}

__host__ __device__ int clc_idx_insert(Real xc, Real zc, Real tdelx, int Nsx_, int Nsz_)
{
	int Ix, Iz;
	int idx_1D;

	Ix = ceil((xc-k_x_min)/tdelx);
	Iz = ceil((zc-k_z_min)/tdelx);

	if (k_dim==2) idx_1D=(k_num_part2-1)-(Ix);
	if (k_dim==3) idx_1D=(k_num_part2-1)-(Iz*Nsx_+Ix);

	return idx_1D;
}

////////////////////////////////////////////////////////////////////////
// open_boundary
__global__ void KERNEL_open_boundary(const Real tdt,part1*P1,part1*TP1,part2*P2,part3*P3,Real space_,int Nsx_, int Nsz_)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type>2) return;
	if(P1[i].p_type<1) return;

	Real tx0,ty0,tz0,xc,yc,zc;									// position
	Real tux0,tuy0,tuz0,uxc,uyc,uzc;						// velocity
	Real t_dt=tdt;
	Real tmp_h=P1[i].h;
	int_t idx_insert;

	int_t p_type=P1[i].p_type;
	int_t i_type=P1[i].i_type;
	int_t buffer_type=P1[i].buffer_type;

	xc=TP1[i].x;												// correct x-directional position
	yc=TP1[i].y;												// correct Y-directional position
	zc=TP1[i].z;												// correct Z-directional position

	// inlet
	if ((buffer_type==1)&&(i_type==2)) {
		if (yc>=L2) {
			TP1[i].i_type=1;
			TP1[i].buffer_type=0;

			idx_insert=clc_idx_insert(xc,zc,tmp_h/h_coeff,Nsx_,Nsz_);

			TP1[idx_insert]=P1[i];
			
			TP1[idx_insert].x=xc;
			TP1[idx_insert].y=L1-tmp_h/(2*h_coeff); 
			//TP1[idx_insert].y=yc-L2+L1-tmp_h/3.000; 
			TP1[idx_insert].z=zc;
			if (k_open_boundary==1) TP1[idx_insert].rho=Inlet_Density;
			//P3[idx_insert].drho=0.0;
		}
	}

	if (yc>=L3){
		TP1[i].buffer_type=2;
		TP1[i].i_type=2;
	}

	if (yc>=L4 && TP1[i].buffer_type==Outlet){
		TP1[i].i_type=3;
	}

	// if (yc<L3 && TP1[i].buffer_type==Outlet){
	// 	TP1[i].buffer_type=0;
	// 	TP1[i].i_type=1;
	// }
}
////////////////////////////////////////////////////////////////////////
// corrector step for Predictor-Corrector time integration
__global__ void KERNEL_xsph2D(int_t inout,int_t*g_str,int_t*g_end,Real tdt,Real ttime,part1*P1,part1*TP1,part2*P2)
{
	int_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type!=inout) return;

	int_t icell,jcell;
	int_t ptypei;
	Real xi,yi;
	Real uxi,uyi;
	Real tux,tuy;																	// velocity
	Real tx0,ty0,xc,yc;														// position ('0' : initial value/'c' : corrected value for Predictor-Corrector time stepping scheme)
	Real flt_si;
	Real tmpx,tmpy;
	Real search_range,tmp_h,tmp_A;
	Real t_dt=tdt;

	tmp_h=P1[i].h;
	tmp_A=calc_tmpA(tmp_h);
	search_range=k_search_kappa*tmp_h;						// search range

	ptypei=P1[i].p_type;

	xi=P1[i].x;
	yi=P1[i].y;
	uxi=TP1[i].ux;
	uyi=TP1[i].uy;
	tx0=P2[i].x0;																// x-directional initial position
	ty0=P2[i].y0;																// x-directional initial position
	flt_si=P1[i].flt_s;
	tux=uxi;
	tuy=uyi;

	Real x_boundary=0.1*cos(PI*ttime)+3.79;

	// calculate I,J,K in cell
	if((k_x_max==k_x_min)){icell=0;}
	else{icell=min(floor((xi-k_x_min)/(k_x_max-k_x_min)*k_NI),k_NI-1);}
	if((k_y_max==k_y_min)){jcell=0;}
	else{jcell=min(floor((yi-k_y_min)/(k_y_max-k_y_min)*k_NJ),k_NJ-1);}
	// out-of-range handling
	if(icell<0) icell=0;	if(jcell<0) jcell=0;

	tmpx=tmpy=0.0;
	for(int_t y=-1;y<=1;y++){
		for(int_t x=-1;x<=1;x++){
			// int_t k=(icell+x)+k_NI*(jcell+y);
			int_t k=idx_cell(icell+x,jcell+y,0);

			if(((icell+x)<0)||((icell+x)>(k_NI-1))||((jcell+y)<0)||((jcell+y)>(k_NJ-1))) continue;
			if(g_str[k]!=cu_memset){
				int_t fend=g_end[k];
				for(int_t j=g_str[k];j<fend;j++){
					Real xj,yj,tdist;
					xj=P1[j].x;
					yj=P1[j].y;

					tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj));
					if(tdist<search_range){
						Real twij,uxj,uyj,mj,rhoj;
						twij=calc_kernel_wij(tmp_A,tmp_h,tdist);
						//p_type_j=p_type_[j];
						uxj=TP1[j].ux;
						uyj=TP1[j].uy;
						mj=P1[j].m;
						rhoj=P1[j].rho;

						tmpx+=k_c_xsph*mj/rhoj*(-uxi+uxj)*twij/flt_si;
						tmpy+=k_c_xsph*mj/rhoj*(-uyi+uyj)*twij/flt_si;
					}
				}
			}
		}
	}

	if(ptypei==MOVING){
		xc=tx0+tux*(t_dt);			// correct x-directional position
		yc=ty0+tuy*(t_dt);			// correct Y-directional position
	}else{
		xc=tx0+(tux+tmpx)*(t_dt)*(ptypei>0);			// correct x-directional position
		yc=ty0+(tuy+tmpy)*(t_dt)*(ptypei>0);			// correct Y-directional position
	}
	TP1[i].x=xc;				// update x-directional position
	TP1[i].y=yc;				// update y-directional position
}
////////////////////////////////////////////////////////////////////////
// corrector step for Predictor-Corrector time integration
__global__ void KERNEL_xsph3D(int_t inout,int_t*g_str,int_t*g_end,Real tdt,Real ttime,part1*P1,part1*TP1,part2*P2)
{
	int_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type!=inout) return;

	int_t ptypei;
	int_t icell,jcell,kcell;
	Real xi,yi,zi;
	Real uxi,uyi,uzi;
	Real tux,tuy,tuz;																	// velocity
	Real tx0,ty0,tz0,xc,yc,zc;												// position ('0' : initial value/'c' : corrected value for Predictor-Corrector time stepping scheme)
	Real flt_si;
	Real tmpx,tmpy,tmpz;
	Real search_range,tmp_h,tmp_A;
	Real t_dt=tdt;

	tmp_h=P1[i].h;
	tmp_A=calc_tmpA(tmp_h);
	search_range=k_search_kappa*tmp_h;								// search range

	ptypei=P1[i].p_type;

	xi=P1[i].x;
	yi=P1[i].y;
	zi=P1[i].z;
	uxi=TP1[i].ux;
	uyi=TP1[i].uy;
	uzi=TP1[i].uz;
	tx0=P2[i].x0;					// x-directional initial position
	ty0=P2[i].y0;					// x-directional initial position
	tz0=P2[i].z0;					// x-directional initial position
	flt_si=P1[i].flt_s;
	tux=uxi;
	tuy=uyi;
	tuz=uzi;

	//Real x_boundary=0.1*cos(PI*ttime)+3.79;

	// calculate I,J,K in cell
	if((k_x_max==k_x_min)){icell=0;}
	else{icell=min(floor((xi-k_x_min)/(k_x_max-k_x_min)*k_NI),k_NI-1);}
	if((k_y_max==k_y_min)){jcell=0;}
	else{jcell=min(floor((yi-k_y_min)/(k_y_max-k_y_min)*k_NJ),k_NJ-1);}
	if((k_z_max==k_z_min)){kcell=0;}
	else{kcell=min(floor((zi-k_z_min)/(k_z_max-k_z_min)*k_NK),k_NK-1);}
	// out-of-range handling
	if(icell<0) icell=0;	if(jcell<0) jcell=0;	if(kcell<0) kcell=0;

	tmpx=tmpy=tmpz=0.0;
	for(int_t z=-1;z<=1;z++){
		for(int_t y=-1;y<=1;y++){
			for(int_t x=-1;x<=1;x++){
				// int_t k=(icell+x)+k_NI*(jcell+y)+k_NI*k_NJ*(kcell+z);
				int_t k=idx_cell(icell+x,jcell+y,kcell+z);

				if(((icell+x)<0)||((icell+x)>(k_NI-1))||((jcell+y)<0)||((jcell+y)>(k_NJ-1))||((kcell+z)<0)||((kcell+z)>(k_NK-1))) continue;
				if(g_str[k]!=cu_memset){
					int_t fend=g_end[k];
					for(int_t j=g_str[k];j<fend;j++){
						Real xj,yj,zj,tdist;
						xj=P1[j].x;
						yj=P1[j].y;
						zj=P1[j].z;

						tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj)+(zi-zj)*(zi-zj));
						if(tdist<search_range){
							Real twij,uxj,uyj,uzj,mj,rhoj;
							twij=calc_kernel_wij(tmp_A,tmp_h,tdist);
							//p_type_j=p_type_[j];
							uxj=TP1[j].ux;
							uyj=TP1[j].uy;
							uzj=TP1[j].uz;
							mj=P1[j].m;
							rhoj=P1[j].rho;

							tmpx+=k_c_xsph*mj/rhoj*(-uxi+uxj)*twij/flt_si;
							tmpy+=k_c_xsph*mj/rhoj*(-uyi+uyj)*twij/flt_si;
							tmpz+=k_c_xsph*mj/rhoj*(-uzi+uzj)*twij/flt_si;
						}
					}
				}
			}
		}
	}

	xc=tx0+(tux+tmpx)*(t_dt)*(ptypei>0);			// correct x-directional position
	yc=ty0+(tuy+tmpy)*(t_dt)*(ptypei>0);			// correct Y-directional position
	zc=tz0+(tuz+tmpz)*(t_dt)*(ptypei>0);			// correct Z-directional position

	TP1[i].x=xc;				// update x-directional position
	TP1[i].y=yc;				// update y-directional position
	TP1[i].z=zc;				// update z-directional position
}
////////////////////////////////////////////////////////////////////////
__global__ void KERNEL_clc_update_density(int_t inout,part1*P1,part1*TP1,part2*P2)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type!=inout) return;

	Real tmp_r=2*TP1[i].rho-P2[i].rho0;
	// update density
	TP1[i].rho=tmp_r;
}

__device__ Real GaussianRandom(Real avg, Real std)
{

	Real v1, v2, s, temp;

	curandState *seed;
	curand_uniform(seed);

	do {
		v1 = 2*curand_uniform(seed)-1;
		v2 = 2*curand_uniform(seed)-1;
		s = v1 * v1 + v2 * v2;

	} while (s>=1||s==0);

	s = sqrt((-2*log(s))/s);

	temp = v1 * s;
	temp = (std * temp) + avg;

	return temp;
}

__device__ Real getRand(curandState *s)
{
            	Real rand_int = curand_uniform(s);
               return rand_int;
}

__device__ Real GaussianRand(curandState *s, Real mu, Real stdv)
{
				Real u1 = getRand(s);
				Real u2 = getRand(s);
			
				Real mag = stdv*sqrt(-2.0*log(u1));
				
				return mag*cos(2*PI*u2)+mu;
}

__global__ void KERNEL_Wind_Interpolation_GFS(const Real tdt, Real tt, Real tend, part1*P1, windab_gfs* WAB, float* sig2z, int num_u, int num_v, int num_w, int num_t, int nt)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;

	if(i>=k_num_part2) return;
	if(P1[i].i_type==3) return;

	bool marker = false; 
	int idx = 0;

	Real Xl, Yl, Zl, Tl;
	Real Xr, Yr, Zr, Tr;
	Real XW, YW, ZW;
	Real KV, KH;

	for(int nx=0; nx<num_u-1; nx++) {

		//if(P1[i].x>=-0.5+nx*0.25&&P1[i].x<-0.25+nx*0.25) { 
		if(P1[i].x>=(-0.5*(2*PI*6378135)/360+nx*0.25*(2*PI*6378135)/360)*20&&P1[i].x<(-0.25*(2*PI*6378135)/360+nx*0.25*(2*PI*6378135)/360)*20) { 

			for(int ny=0; ny<num_v-1; ny++) {

				//if(P1[i].y>=-0.5+ny*0.25&&P1[i].y<-0.25+ny*0.25) { 
				if(P1[i].y>=(-0.5*(2*PI*6378135)/360+ny*0.25*(2*PI*6378135)/360)*20&&P1[i].y<(-0.25*(2*PI*6378135)/360+ny*0.25*(2*PI*6378135)/360)*20) { 

					for(int nz=0; nz<num_w-1; nz++) {

						idx = nx*num_v*num_w*num_t + ny*num_w*num_t + nz*num_t + nt;

						if(P1[i].z>=sig2z[idx]&&P1[i].z<sig2z[idx+num_t]) {

						Xl = (P1[i].x-(-0.5*(2*PI*6378135)/360+nx*0.25*(2*PI*6378135)/360)*20)/(0.25*(2*PI*6378135)*20/360);
						Yl = (P1[i].y-(-0.5*(2*PI*6378135)/360+ny*0.25*(2*PI*6378135)/360)*20)/(0.25*(2*PI*6378135)*20/360);
						Zl = (P1[i].z-sig2z[idx])/(sig2z[idx+num_t]-sig2z[idx]);
						Tl = (tt-nt*3*3600)/(3*3600);

						Xr = 1-Xl;
						Yr = 1-Yl;
						Zr = 1-Zl;
						Tr = 1-Tl;

						XW = Xr*Yr*Zr*Tr*WAB[idx].UWND + Xr*Yr*Zr*Tl*WAB[idx+1].UWND
							+ Xr*Yr*Zl*Tr*WAB[idx+num_t].UWND + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].UWND
							+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].UWND + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].UWND
							+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].UWND + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].UWND
							+ 0
							+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].UWND + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].UWND
							+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].UWND + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].UWND
							+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].UWND + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].UWND
							+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].UWND + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].UWND;

						YW = Xr*Yr*Zr*Tr*WAB[idx].VWND + Xr*Yr*Zr*Tl*WAB[idx+1].VWND
							+ Xr*Yr*Zl*Tr*WAB[idx+num_t].VWND + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].VWND
							+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].VWND + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].VWND
							+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].VWND + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].VWND
							+ 0
							+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].VWND + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].VWND
							+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].VWND + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].VWND
							+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].VWND + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].VWND
							+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].VWND + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].VWND;

						ZW = Xr*Yr*Zr*Tr*WAB[idx].WWND + Xr*Yr*Zr*Tl*WAB[idx+1].WWND
							+ Xr*Yr*Zl*Tr*WAB[idx+num_t].WWND + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].WWND
							+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].WWND + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].WWND
							+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].WWND + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].WWND
							+ 0
							+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].WWND + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].WWND
							+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].WWND + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].WWND
							+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].WWND + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].WWND
							+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].WWND + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].WWND;

						// KV = Xr*Yr*Zr*Tr*WAB[idx].KVER + Xr*Yr*Zr*Tl*WAB[idx+1].KVER
						// 	+ Xr*Yr*Zl*Tr*WAB[idx+num_t].KVER + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].KVER
						// 	+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].KVER + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].KVER
						// 	+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].KVER + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].KVER
						// 	+ 0
						// 	+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].KVER + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].KVER
						// 	+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].KVER + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].KVER
						// 	+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].KVER + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].KVER
						// 	+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].KVER + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].KVER;

						// KH = Xr*Yr*Zr*Tr*WAB[idx].KHOR + Xr*Yr*Zr*Tl*WAB[idx+1].KHOR
						// 	+ Xr*Yr*Zl*Tr*WAB[idx+num_t].KHOR + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].KHOR
						// 	+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].KHOR + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].KHOR
						// 	+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].KHOR + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].KHOR
						// 	+ 0
						// 	+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].KHOR + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].KHOR
						// 	+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].KHOR + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].KHOR
						// 	+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].KHOR + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].KHOR
						// 	+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].KHOR + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].KHOR;

						// P1[i].xwind = XW*360 / (2*PI*6378135);
						// P1[i].ywind = YW*360 / (2*PI*6378135);
						// P1[i].zwind = ZW*360 / (2*PI*6378135);

						P1[i].xwind = XW;
						P1[i].ywind = YW;
						P1[i].zwind = ZW;
						//P1[i].khor = KH;
						//P1[i].kver = KV;

						marker = true;		
						P1[i].p_type = 2;

						//printf("1st= %1.10f\n", Xr*Yr*Zr*Tr*WAB[idx].UWND + Xr*Yr*Zr*Tl*WAB[idx+1].UWND);
						//printf("Xl=%1.10f, Yl=%1.10f, TL= %1.10f\n", Xl, Yl, Tl);
						//printf("Xwind=%1.10f, Ywind=%1.10f, Zwind= %1.10f\n", P1[i].xwind, P1[i].ywind, P1[i].zwind); 

						/*

						if(P1[i].z>=sig2z[nx][ny][nz][nt]&&P1[i].z<sig2z[nx][ny][nz+1][nt]) { //printf("1"); 

							Real Xl, Yl, Zl, Tl;
							Real Xr, Yr, Zr, Tr;
							Real XW, YW, ZW;

							Xl = (P1[i].x-(-0.5+nx*0.25))/0.25;
							Yl = (P1[i].y-(-0.5+ny*0.25))/0.25;
							Zl = (P1[i].z-sig2z[nx][ny][nz][nt])/(sig2z[nx][ny][nz+1][nt]-sig2z[nx][ny][nz][nt]);
							Tl = (tt-nt*3*3600)/(3*3600);

							Xr = 1-Xl;
							Yr = 1-Yl;
							Zr = 1-Zl;
							Tr = 1-Tl;

							XW = Xr*Yr*Zr*Tr*WAB[nx][ny][nz][nt].UWND + Xr*Yr*Zr*Tl*WAB[nx][ny][nz][nt+1].UWND
											+ Xr*Yr*Zl*Tr*WAB[nx][ny][nz+1][nt].UWND + Xr*Yr*Zl*Tl*WAB[nx][ny][nz+1][nt+1].UWND
											+ Xr*Yl*Zr*Tr*WAB[nx][ny+1][nz][nt].UWND + Xr*Yl*Zr*Tl*WAB[nx][ny+1][nz][nt+1].UWND
											+ Xr*Yl*Zl*Tr*WAB[nx][ny+1][nz+1][nt].UWND + Xr*Yl*Zl*Tl*WAB[nx][ny+1][nz+1][nt+1].UWND
											+ 0
											+ Xl*Yr*Zr*Tr*WAB[nx+1][ny][nz][nt].UWND + Xl*Yr*Zr*Tl*WAB[nx+1][ny][nz][nt+1].UWND
											+ Xl*Yr*Zl*Tr*WAB[nx+1][ny][nz+1][nt].UWND + Xl*Yr*Zl*Tl*WAB[nx+1][ny][nz+1][nt+1].UWND
											+ Xl*Yl*Zr*Tr*WAB[nx+1][ny+1][nz][nt].UWND + Xl*Yl*Zr*Tl*WAB[nx+1][ny+1][nz][nt+1].UWND
											+ Xl*Yl*Zl*Tr*WAB[nx+1][ny+1][nz+1][nt].UWND + Xl*Yl*Zl*Tl*WAB[nx+1][ny+1][nz+1][nt+1].UWND;

							YW = Xr*Yr*Zr*Tr*WAB[nx][ny][nz][nt].VWND + Xr*Yr*Zr*Tl*WAB[nx][ny][nz][nt+1].VWND
											+ Xr*Yr*Zl*Tr*WAB[nx][ny][nz+1][nt].VWND + Xr*Yr*Zl*Tl*WAB[nx][ny][nz+1][nt+1].VWND
											+ Xr*Yl*Zr*Tr*WAB[nx][ny+1][nz][nt].VWND + Xr*Yl*Zr*Tl*WAB[nx][ny+1][nz][nt+1].VWND
											+ Xr*Yl*Zl*Tr*WAB[nx][ny+1][nz+1][nt].VWND + Xr*Yl*Zl*Tl*WAB[nx][ny+1][nz+1][nt+1].VWND
											+ 0
											+ Xl*Yr*Zr*Tr*WAB[nx+1][ny][nz][nt].VWND + Xl*Yr*Zr*Tl*WAB[nx+1][ny][nz][nt+1].VWND
											+ Xl*Yr*Zl*Tr*WAB[nx+1][ny][nz+1][nt].VWND + Xl*Yr*Zl*Tl*WAB[nx+1][ny][nz+1][nt+1].VWND
											+ Xl*Yl*Zr*Tr*WAB[nx+1][ny+1][nz][nt].VWND + Xl*Yl*Zr*Tl*WAB[nx+1][ny+1][nz][nt+1].VWND
											+ Xl*Yl*Zl*Tr*WAB[nx+1][ny+1][nz+1][nt].VWND + Xl*Yl*Zl*Tl*WAB[nx+1][ny+1][nz+1][nt+1].VWND;

							ZW = Xr*Yr*Zr*Tr*WAB[nx][ny][nz][nt].WWND + Xr*Yr*Zr*Tl*WAB[nx][ny][nz][nt+1].WWND
											+ Xr*Yr*Zl*Tr*WAB[nx][ny][nz+1][nt].WWND + Xr*Yr*Zl*Tl*WAB[nx][ny][nz+1][nt+1].WWND
											+ Xr*Yl*Zr*Tr*WAB[nx][ny+1][nz][nt].WWND + Xr*Yl*Zr*Tl*WAB[nx][ny+1][nz][nt+1].WWND
											+ Xr*Yl*Zl*Tr*WAB[nx][ny+1][nz+1][nt].WWND + Xr*Yl*Zl*Tl*WAB[nx][ny+1][nz+1][nt+1].WWND
											+ 0
											+ Xl*Yr*Zr*Tr*WAB[nx+1][ny][nz][nt].WWND + Xl*Yr*Zr*Tl*WAB[nx+1][ny][nz][nt+1].WWND
											+ Xl*Yr*Zl*Tr*WAB[nx+1][ny][nz+1][nt].WWND + Xl*Yr*Zl*Tl*WAB[nx+1][ny][nz+1][nt+1].WWND
											+ Xl*Yl*Zr*Tr*WAB[nx+1][ny+1][nz][nt].WWND + Xl*Yl*Zr*Tl*WAB[nx+1][ny+1][nz][nt+1].WWND
											+ Xl*Yl*Zl*Tr*WAB[nx+1][ny+1][nz+1][nt].WWND + Xl*Yl*Zl*Tl*WAB[nx+1][ny+1][nz+1][nt+1].WWND;

							P1[i].xwind = XW*360 / (2*PI*6378135);
							P1[i].ywind = YW*360 / (2*PI*6378135);
							P1[i].zwind = ZW*360 / (2*PI*6378135);

							marker = true;		

							//printf("Xwind=%f, Ywind=%f, Zwind= %f\n", P1[i].xwind, P1[i].ywind, P1[i].zwind); 

							*/


						}
						else if(P1[i].z<sig2z[nx*num_v*num_w*num_t + ny*num_w*num_t + nt]) {

							idx = idx + num_t;

							Real Xl, Yl, Zl, Tl;
							Real Xr, Yr, Zr, Tr;
							Real XW, YW, ZW;
	
							Xl = (P1[i].x-(-0.5*(2*PI*6378135)/360+nx*0.25*(2*PI*6378135)/360)*20)/(0.25*(2*PI*6378135)*20/360);
							Yl = (P1[i].y-(-0.5*(2*PI*6378135)/360+ny*0.25*(2*PI*6378135)/360)*20)/(0.25*(2*PI*6378135)*20/360);
							Zl = (P1[i].z-sig2z[idx])/(sig2z[idx+num_t]-sig2z[idx]);
							Tl = (tt-nt*3*3600)/(3*3600);
	
							Xr = 1-Xl;
							Yr = 1-Yl;
							Zr = 1-Zl;
							Tr = 1-Tl;
	
							XW = Xr*Yr*Zr*Tr*WAB[idx].UWND + Xr*Yr*Zr*Tl*WAB[idx+1].UWND
								+ Xr*Yr*Zl*Tr*WAB[idx+num_t].UWND + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].UWND
								+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].UWND + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].UWND
								+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].UWND + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].UWND
								+ 0
								+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].UWND + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].UWND
								+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].UWND + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].UWND
								+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].UWND + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].UWND
								+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].UWND + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].UWND;
	
							YW = Xr*Yr*Zr*Tr*WAB[idx].VWND + Xr*Yr*Zr*Tl*WAB[idx+1].VWND
								+ Xr*Yr*Zl*Tr*WAB[idx+num_t].VWND + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].VWND
								+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].VWND + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].VWND
								+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].VWND + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].VWND
								+ 0
								+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].VWND + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].VWND
								+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].VWND + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].VWND
								+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].VWND + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].VWND
								+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].VWND + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].VWND;
	
							ZW = Xr*Yr*Zr*Tr*WAB[idx].WWND + Xr*Yr*Zr*Tl*WAB[idx+1].WWND
								+ Xr*Yr*Zl*Tr*WAB[idx+num_t].WWND + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].WWND
								+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].WWND + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].WWND
								+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].WWND + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].WWND
								+ 0
								+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].WWND + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].WWND
								+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].WWND + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].WWND
								+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].WWND + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].WWND
								+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].WWND + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].WWND;
	
							// KV = Xr*Yr*Zr*Tr*WAB[idx].KVER + Xr*Yr*Zr*Tl*WAB[idx+1].KVER
							// 	+ Xr*Yr*Zl*Tr*WAB[idx+num_t].KVER + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].KVER
							// 	+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].KVER + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].KVER
							// 	+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].KVER + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].KVER
							// 	+ 0
							// 	+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].KVER + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].KVER
							// 	+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].KVER + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].KVER
							// 	+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].KVER + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].KVER
							// 	+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].KVER + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].KVER;
	
							// KH = Xr*Yr*Zr*Tr*WAB[idx].KHOR + Xr*Yr*Zr*Tl*WAB[idx+1].KHOR
							// 	+ Xr*Yr*Zl*Tr*WAB[idx+num_t].KHOR + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].KHOR
							// 	+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].KHOR + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].KHOR
							// 	+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].KHOR + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].KHOR
							// 	+ 0
							// 	+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].KHOR + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].KHOR
							// 	+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].KHOR + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].KHOR
							// 	+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].KHOR + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].KHOR
							// 	+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].KHOR + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].KHOR;
	
							// P1[i].xwind = XW*360 / (2*PI*6378135);
							// P1[i].ywind = YW*360 / (2*PI*6378135);
							// P1[i].zwind = ZW*360 / (2*PI*6378135);
	
							P1[i].xwind = XW;
							P1[i].ywind = YW;
							P1[i].zwind = ZW;
							//P1[i].khor = KH;
							//P1[i].kver = KV;

							marker = true;		
							P1[i].p_type = 3;

							idx = idx - num_t;

							}
					}		
				}
			} 
		}
	} 

	if (marker==false) {
		P1[i].xwind = 0;
		P1[i].ywind = 0;
		P1[i].zwind = 0;
		//P1[i].khor = 0;
		//P1[i].kver = 0;
		P1[i].p_type = 1;
	}
	
	marker = false;
}

__global__ void KERNEL_Wind_Interpolation_GDAS(const Real tdt, Real tt, Real tend, part1*P1, windab_gdas* WAB, float* pblh, int num_u, int num_v, int num_w, int num_t, int nt)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;

	if(i>=k_num_part2) return;
	if(P1[i].i_type==3) return;

	bool marker = false; 
	int idx = 0;

	Real Xl, Yl, Zl, Tl;
	Real Xr, Yr, Zr, Tr;
	Real XW, YW, ZW;
	Real KV, KH;

	Real SU, SV, SW, DSW;
	Real RHO, DRHO;

	for(int nx=0; nx<num_u-1; nx++) {

		//if(P1[i].x>=(-9+nx)*GSIZE&&P1[i].x<(-9+nx+1)*GSIZE) { 
		if(P1[i].x>=MINX+nx&&P1[i].x<MINX+nx+1) { 

			for(int ny=0; ny<num_v-1; ny++) {

				//if(P1[i].y>=(-2+ny)*GSIZE&&P1[i].y<(-2+ny+1)*GSIZE) { 
				if(P1[i].y>=MINY+ny&&P1[i].y<MINY+ny+1) { 

					for(int nz=0; nz<num_w-1; nz++) {

						idx = nx*num_v*num_w*num_t + ny*num_w*num_t + nz*num_t + nt;

						if(P1[i].z>=WAB[idx].HGTS&&P1[i].z<WAB[idx+num_t].HGTS) { // *360 / (2*PI*6378135)

						//Xl = (P1[i].x-(-9+nx)*GSIZE)/GSIZE;
						Xl = (P1[i].x-(MINX+nx));
						//Yl = (P1[i].y-(-2+ny)*GSIZE)/GSIZE;
						Yl = (P1[i].y-(MINY+ny));
						Zl = (P1[i].z-WAB[idx].HGTS)/(WAB[idx+num_t].HGTS-WAB[idx].HGTS);
						Tl = (tt-nt*3*3600)/(3*3600);

						Xr = 1-Xl;
						Yr = 1-Yl;
						Zr = 1-Zl;
						Tr = 1-Tl;

						XW = Xr*Yr*Zr*Tr*WAB[idx].UWND + Xr*Yr*Zr*Tl*WAB[idx+1].UWND
							+ Xr*Yr*Zl*Tr*WAB[idx+num_t].UWND + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].UWND
							+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].UWND + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].UWND
							+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].UWND + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].UWND
							+ 0
							+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].UWND + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].UWND
							+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].UWND + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].UWND
							+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].UWND + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].UWND
							+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].UWND + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].UWND;

						YW = Xr*Yr*Zr*Tr*WAB[idx].VWND + Xr*Yr*Zr*Tl*WAB[idx+1].VWND
							+ Xr*Yr*Zl*Tr*WAB[idx+num_t].VWND + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].VWND
							+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].VWND + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].VWND
							+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].VWND + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].VWND
							+ 0
							+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].VWND + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].VWND
							+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].VWND + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].VWND
							+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].VWND + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].VWND
							+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].VWND + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].VWND;

						ZW = Xr*Yr*Zr*Tr*WAB[idx].WWND + Xr*Yr*Zr*Tl*WAB[idx+1].WWND
							+ Xr*Yr*Zl*Tr*WAB[idx+num_t].WWND + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].WWND
							+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].WWND + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].WWND
							+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].WWND + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].WWND
							+ 0
							+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].WWND + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].WWND
							+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].WWND + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].WWND
							+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].WWND + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].WWND
							+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].WWND + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].WWND;

						KV = Xr*Yr*Zr*Tr*WAB[idx].KVER + Xr*Yr*Zr*Tl*WAB[idx+1].KVER
							+ Xr*Yr*Zl*Tr*WAB[idx+num_t].KVER + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].KVER
							+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].KVER + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].KVER
							+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].KVER + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].KVER
							+ 0
							+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].KVER + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].KVER
							+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].KVER + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].KVER
							+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].KVER + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].KVER
							+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].KVER + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].KVER;

						KH = Xr*Yr*Zr*Tr*WAB[idx].KHOR + Xr*Yr*Zr*Tl*WAB[idx+1].KHOR
							+ Xr*Yr*Zl*Tr*WAB[idx+num_t].KHOR + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].KHOR
							+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].KHOR + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].KHOR
							+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].KHOR + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].KHOR
							+ 0
							+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].KHOR + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].KHOR
							+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].KHOR + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].KHOR
							+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].KHOR + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].KHOR
							+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].KHOR + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].KHOR;

						SU = Xr*Yr*Zr*Tr*WAB[idx].SIGU + Xr*Yr*Zr*Tl*WAB[idx+1].SIGU
							+ Xr*Yr*Zl*Tr*WAB[idx+num_t].SIGU + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].SIGU
							+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].SIGU + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].SIGU
							+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].SIGU + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].SIGU
							+ 0
							+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].SIGU + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].SIGU
							+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].SIGU + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].SIGU
							+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].SIGU + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].SIGU
							+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].SIGU + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].SIGU;

						SV = Xr*Yr*Zr*Tr*WAB[idx].SIGV + Xr*Yr*Zr*Tl*WAB[idx+1].SIGV
							+ Xr*Yr*Zl*Tr*WAB[idx+num_t].SIGV + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].SIGV
							+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].SIGV + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].SIGV
							+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].SIGV + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].SIGV
							+ 0
							+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].SIGV + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].SIGV
							+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].SIGV + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].SIGV
							+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].SIGV + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].SIGV
							+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].SIGV + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].SIGV;

						SW = Xr*Yr*Zr*Tr*WAB[idx].SIGW + Xr*Yr*Zr*Tl*WAB[idx+1].SIGW
							+ Xr*Yr*Zl*Tr*WAB[idx+num_t].SIGW + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].SIGW
							+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].SIGW + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].SIGW
							+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].SIGW + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].SIGW
							+ 0
							+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].SIGW + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].SIGW
							+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].SIGW + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].SIGW
							+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].SIGW + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].SIGW
							+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].SIGW + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].SIGW;

						DSW = Xr*Yr*Zr*Tr*WAB[idx].DSIGW + Xr*Yr*Zr*Tl*WAB[idx+1].DSIGW
							+ Xr*Yr*Zl*Tr*WAB[idx+num_t].DSIGW + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].DSIGW
							+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].DSIGW + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].DSIGW
							+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].DSIGW + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].DSIGW
							+ 0
							+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].DSIGW + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].DSIGW
							+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].DSIGW + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].DSIGW
							+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].DSIGW + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].DSIGW
							+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].DSIGW + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].DSIGW;

						RHO = Xr*Yr*Zr*Tr*WAB[idx].rho + Xr*Yr*Zr*Tl*WAB[idx+1].rho
							+ Xr*Yr*Zl*Tr*WAB[idx+num_t].rho + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].rho
							+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].rho + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].rho
							+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].rho + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].rho
							+ 0
							+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].rho + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].rho
							+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].rho + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].rho
							+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].rho + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].rho
							+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].rho + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].rho;

						DRHO = Xr*Yr*Zr*Tr*WAB[idx].drho + Xr*Yr*Zr*Tl*WAB[idx+1].drho
							+ Xr*Yr*Zl*Tr*WAB[idx+num_t].drho + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].drho
							+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].drho + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].drho
							+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].drho + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].drho
							+ 0
							+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].drho + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].drho
							+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].drho + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].drho
							+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].drho + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].drho
							+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].drho + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].drho;

						P1[i].xwind = XW*360 / (2*PI*6378135);
						P1[i].ywind = YW*360 / (2*PI*6378135);
						P1[i].zwind = ZW;//*360 / (2*PI*6378135);

						P1[i].sigu = SU*360 / (2*PI*6378135);
						P1[i].sigv = SV*360 / (2*PI*6378135);
						P1[i].sigw = SW;//*360 / (2*PI*6378135);
						P1[i].dsigw = DSW;

						// P1[i].xwind = XW;
						// P1[i].ywind = YW;
						// P1[i].zwind = ZW;

						P1[i].khor = KH*360 / (2*PI*6378135);
						P1[i].kver = KV*360 / (2*PI*6378135);

						P1[i].disp_rho = RHO;
						P1[i].disp_drho = DRHO;

						marker = true;		
						P1[i].p_type = 2;

						printf("delt = %f\n", WAB[idx].HGTS*WAB[idx].HGTS/15/15/(8*SW*SW*5));

						//printf("sigu = %1.8f, sigv = %1.8f, sigw = %1.8f, dsigw = %1.8f\n", P1[i].sigu, P1[i].sigv, P1[i].sigw, P1[i].dsigw);

						//printf("Xl=%1.10f, Yl=%1.10f, TL= %1.10f\n", Xl, Yl, Tl);
						//printf("Xwind=%1.10f, Ywind=%1.10f, Zwind= %1.10f\n", P1[i].xwind, P1[i].ywind, P1[i].zwind); 

						/*

						if(P1[i].z>=sig2z[nx][ny][nz][nt]&&P1[i].z<sig2z[nx][ny][nz+1][nt]) { //printf("1"); 

							Real Xl, Yl, Zl, Tl;
							Real Xr, Yr, Zr, Tr;
							Real XW, YW, ZW;

							Xl = (P1[i].x-(-0.5+nx*0.25))/0.25;
							Yl = (P1[i].y-(-0.5+ny*0.25))/0.25;
							Zl = (P1[i].z-sig2z[nx][ny][nz][nt])/(sig2z[nx][ny][nz+1][nt]-sig2z[nx][ny][nz][nt]);
							Tl = (tt-nt*3*3600)/(3*3600);

							Xr = 1-Xl;
							Yr = 1-Yl;
							Zr = 1-Zl;
							Tr = 1-Tl;

							XW = Xr*Yr*Zr*Tr*WAB[nx][ny][nz][nt].UWND + Xr*Yr*Zr*Tl*WAB[nx][ny][nz][nt+1].UWND
											+ Xr*Yr*Zl*Tr*WAB[nx][ny][nz+1][nt].UWND + Xr*Yr*Zl*Tl*WAB[nx][ny][nz+1][nt+1].UWND
											+ Xr*Yl*Zr*Tr*WAB[nx][ny+1][nz][nt].UWND + Xr*Yl*Zr*Tl*WAB[nx][ny+1][nz][nt+1].UWND
											+ Xr*Yl*Zl*Tr*WAB[nx][ny+1][nz+1][nt].UWND + Xr*Yl*Zl*Tl*WAB[nx][ny+1][nz+1][nt+1].UWND
											+ 0
											+ Xl*Yr*Zr*Tr*WAB[nx+1][ny][nz][nt].UWND + Xl*Yr*Zr*Tl*WAB[nx+1][ny][nz][nt+1].UWND
											+ Xl*Yr*Zl*Tr*WAB[nx+1][ny][nz+1][nt].UWND + Xl*Yr*Zl*Tl*WAB[nx+1][ny][nz+1][nt+1].UWND
											+ Xl*Yl*Zr*Tr*WAB[nx+1][ny+1][nz][nt].UWND + Xl*Yl*Zr*Tl*WAB[nx+1][ny+1][nz][nt+1].UWND
											+ Xl*Yl*Zl*Tr*WAB[nx+1][ny+1][nz+1][nt].UWND + Xl*Yl*Zl*Tl*WAB[nx+1][ny+1][nz+1][nt+1].UWND;

							YW = Xr*Yr*Zr*Tr*WAB[nx][ny][nz][nt].VWND + Xr*Yr*Zr*Tl*WAB[nx][ny][nz][nt+1].VWND
											+ Xr*Yr*Zl*Tr*WAB[nx][ny][nz+1][nt].VWND + Xr*Yr*Zl*Tl*WAB[nx][ny][nz+1][nt+1].VWND
											+ Xr*Yl*Zr*Tr*WAB[nx][ny+1][nz][nt].VWND + Xr*Yl*Zr*Tl*WAB[nx][ny+1][nz][nt+1].VWND
											+ Xr*Yl*Zl*Tr*WAB[nx][ny+1][nz+1][nt].VWND + Xr*Yl*Zl*Tl*WAB[nx][ny+1][nz+1][nt+1].VWND
											+ 0
											+ Xl*Yr*Zr*Tr*WAB[nx+1][ny][nz][nt].VWND + Xl*Yr*Zr*Tl*WAB[nx+1][ny][nz][nt+1].VWND
											+ Xl*Yr*Zl*Tr*WAB[nx+1][ny][nz+1][nt].VWND + Xl*Yr*Zl*Tl*WAB[nx+1][ny][nz+1][nt+1].VWND
											+ Xl*Yl*Zr*Tr*WAB[nx+1][ny+1][nz][nt].VWND + Xl*Yl*Zr*Tl*WAB[nx+1][ny+1][nz][nt+1].VWND
											+ Xl*Yl*Zl*Tr*WAB[nx+1][ny+1][nz+1][nt].VWND + Xl*Yl*Zl*Tl*WAB[nx+1][ny+1][nz+1][nt+1].VWND;

							ZW = Xr*Yr*Zr*Tr*WAB[nx][ny][nz][nt].WWND + Xr*Yr*Zr*Tl*WAB[nx][ny][nz][nt+1].WWND
											+ Xr*Yr*Zl*Tr*WAB[nx][ny][nz+1][nt].WWND + Xr*Yr*Zl*Tl*WAB[nx][ny][nz+1][nt+1].WWND
											+ Xr*Yl*Zr*Tr*WAB[nx][ny+1][nz][nt].WWND + Xr*Yl*Zr*Tl*WAB[nx][ny+1][nz][nt+1].WWND
											+ Xr*Yl*Zl*Tr*WAB[nx][ny+1][nz+1][nt].WWND + Xr*Yl*Zl*Tl*WAB[nx][ny+1][nz+1][nt+1].WWND
											+ 0
											+ Xl*Yr*Zr*Tr*WAB[nx+1][ny][nz][nt].WWND + Xl*Yr*Zr*Tl*WAB[nx+1][ny][nz][nt+1].WWND
											+ Xl*Yr*Zl*Tr*WAB[nx+1][ny][nz+1][nt].WWND + Xl*Yr*Zl*Tl*WAB[nx+1][ny][nz+1][nt+1].WWND
											+ Xl*Yl*Zr*Tr*WAB[nx+1][ny+1][nz][nt].WWND + Xl*Yl*Zr*Tl*WAB[nx+1][ny+1][nz][nt+1].WWND
											+ Xl*Yl*Zl*Tr*WAB[nx+1][ny+1][nz+1][nt].WWND + Xl*Yl*Zl*Tl*WAB[nx+1][ny+1][nz+1][nt+1].WWND;

							P1[i].xwind = XW*360 / (2*PI*6378135);
							P1[i].ywind = YW*360 / (2*PI*6378135);
							P1[i].zwind = ZW*360 / (2*PI*6378135);

							marker = true;		

							//printf("Xwind=%f, Ywind=%f, Zwind= %f\n", P1[i].xwind, P1[i].ywind, P1[i].zwind); 

							*/


						}
						// else if(P1[i].z<sig2z[nx*num_v*num_w*num_t + ny*num_w*num_t + nt]) {

						// 	idx = idx + num_t;

						// 	Real Xl, Yl, Zl, Tl;
						// 	Real Xr, Yr, Zr, Tr;
						// 	Real XW, YW, ZW;
	
						// 	Xl = (P1[i].x-(-0.5*(2*PI*6378135)/360+nx*0.25*(2*PI*6378135)/360)*20)/(0.25*(2*PI*6378135)*20/360);
						// 	Yl = (P1[i].y-(-0.5*(2*PI*6378135)/360+ny*0.25*(2*PI*6378135)/360)*20)/(0.25*(2*PI*6378135)*20/360);
						// 	Zl = (P1[i].z-sig2z[idx])/(sig2z[idx+num_t]-sig2z[idx]);
						// 	Tl = (tt-nt*3*3600)/(3*3600);
	
						// 	Xr = 1-Xl;
						// 	Yr = 1-Yl;
						// 	Zr = 1-Zl;
						// 	Tr = 1-Tl;
	
						// 	XW = Xr*Yr*Zr*Tr*WAB[idx].UWND + Xr*Yr*Zr*Tl*WAB[idx+1].UWND
						// 		+ Xr*Yr*Zl*Tr*WAB[idx+num_t].UWND + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].UWND
						// 		+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].UWND + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].UWND
						// 		+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].UWND + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].UWND
						// 		+ 0
						// 		+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].UWND + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].UWND
						// 		+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].UWND + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].UWND
						// 		+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].UWND + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].UWND
						// 		+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].UWND + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].UWND;
	
						// 	YW = Xr*Yr*Zr*Tr*WAB[idx].VWND + Xr*Yr*Zr*Tl*WAB[idx+1].VWND
						// 		+ Xr*Yr*Zl*Tr*WAB[idx+num_t].VWND + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].VWND
						// 		+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].VWND + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].VWND
						// 		+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].VWND + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].VWND
						// 		+ 0
						// 		+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].VWND + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].VWND
						// 		+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].VWND + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].VWND
						// 		+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].VWND + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].VWND
						// 		+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].VWND + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].VWND;
	
						// 	ZW = Xr*Yr*Zr*Tr*WAB[idx].WWND + Xr*Yr*Zr*Tl*WAB[idx+1].WWND
						// 		+ Xr*Yr*Zl*Tr*WAB[idx+num_t].WWND + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].WWND
						// 		+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].WWND + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].WWND
						// 		+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].WWND + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].WWND
						// 		+ 0
						// 		+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].WWND + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].WWND
						// 		+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].WWND + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].WWND
						// 		+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].WWND + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].WWND
						// 		+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].WWND + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].WWND;
	
						// 	KV = Xr*Yr*Zr*Tr*WAB[idx].KVER + Xr*Yr*Zr*Tl*WAB[idx+1].KVER
						// 		+ Xr*Yr*Zl*Tr*WAB[idx+num_t].KVER + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].KVER
						// 		+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].KVER + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].KVER
						// 		+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].KVER + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].KVER
						// 		+ 0
						// 		+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].KVER + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].KVER
						// 		+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].KVER + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].KVER
						// 		+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].KVER + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].KVER
						// 		+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].KVER + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].KVER;
	
						// 	KH = Xr*Yr*Zr*Tr*WAB[idx].KHOR + Xr*Yr*Zr*Tl*WAB[idx+1].KHOR
						// 		+ Xr*Yr*Zl*Tr*WAB[idx+num_t].KHOR + Xr*Yr*Zl*Tl*WAB[idx+num_t+1].KHOR
						// 		+ Xr*Yl*Zr*Tr*WAB[idx+num_w*num_t].KHOR + Xr*Yl*Zr*Tl*WAB[idx+num_w*num_t+1].KHOR
						// 		+ Xr*Yl*Zl*Tr*WAB[idx+num_w*num_t+num_t].KHOR + Xr*Yl*Zl*Tl*WAB[idx+num_w*num_t+num_t+1].KHOR
						// 		+ 0
						// 		+ Xl*Yr*Zr*Tr*WAB[idx+num_v*num_w*num_t].KHOR + Xl*Yr*Zr*Tl*WAB[idx+num_v*num_w*num_t+1].KHOR
						// 		+ Xl*Yr*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_t].KHOR + Xl*Yr*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_t+1].KHOR
						// 		+ Xl*Yl*Zr*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t].KHOR + Xl*Yl*Zr*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+1].KHOR
						// 		+ Xl*Yl*Zl*Tr*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t].KHOR + Xl*Yl*Zl*Tl*WAB[idx+num_v*num_w*num_t+num_w*num_t+num_t+1].KHOR;
	
						// 	// P1[i].xwind = XW*360 / (2*PI*6378135);
						// 	// P1[i].ywind = YW*360 / (2*PI*6378135);
						// 	// P1[i].zwind = ZW*360 / (2*PI*6378135);
	
						// 	P1[i].xwind = XW;
						// 	P1[i].ywind = YW;
						// 	P1[i].zwind = ZW;
						// 	P1[i].khor = KH;
						// 	P1[i].kver = KV;

						// 	marker = true;		
						// 	P1[i].p_type = 3;

						// 	idx = idx - num_t;

						// 	}
					}		
				}
			} 
		}
	} 

	if (marker==false) {
		P1[i].xwind = 0;
		P1[i].ywind = 0;
		P1[i].zwind = 0;
		P1[i].khor = 0;
		P1[i].kver = 0;
		P1[i].p_type = 1;

		P1[i].sigu = 0;
		P1[i].sigv = 0;
		P1[i].sigw = 0;
		P1[i].dsigw = 0;

		P1[i].disp_rho = 0;
		P1[i].disp_drho = 0;
	}
	
	marker = false;

}

__global__ void KERNEL_time_update_Dispersion(windab_gdas* WAB, float* pblh,const Real tdt, Real tt, Real tend, part1*P1,part2*P2)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;

	// if(i>=k_num_part2) return;
	// if(P1[i].i_type!=inout) return;

	unsigned int seed = i;
	curandState ss;
	curand_init(seed, 0, 0, &ss);


	if(i>=k_num_part2) return;
	//if(P1[i].p_type==0) return;
	if(P1[i].i_type==3) return;

	Real tx0,ty0,tz0,ts0,xc,yc,zc,sc;									// position
	Real tux0,tuy0,tuz0,uxc,uyc,uzc;						// velocity
	Real tux,tuy,tuz;														// velocity
	Real dux_dt,duy_dt,duz_dt;									// accleration (time derivative of velocity)

	Real Tu = 10800;
	Real Tv = 10800;
	Real Tw = 5;

	// Tu=10000;
	// Tv=10000;
	// Tw=10000;

	Real KH, KV;
	
	Real t_dt=tdt;

	Real Ru = exp(-t_dt/Tu);
	Real Rv = exp(-t_dt/Tv);
	Real Rw = exp(-t_dt/Tw);

	Real xwind, ywind, zwind;

	xwind = P1[i].ywind;
	ywind = P1[i].xwind;
	zwind = P1[i].zwind;

	if(P1[i].z<50&&zwind<0){
		zwind = -zwind;
	}

	//zwind = 0;
	KH = P1[i].khor;
	KV = P1[i].kver;

	//printf("sig_U = %f\n", sqrt(KH/Tu));
	//printf("sig_W = %f\n", sqrt(KV/Tw));

	// xwind = 1.0;
	// ywind = 0.3*sin(PI*3*tt/tend);
	// zwind = 0.0;

	Real mu = 0.0;
	Real stdv = 1;


	int_t buffer_type=P1[i].buffer_type;
	int_t p_type_i=P1[i].p_type;


	tx0=P2[i].x0;														// x-directional initial position
	ty0=P2[i].y0;														// x-directional initial position
	tz0=P2[i].z0;														// x-directional initial position
	ts0=P2[i].sigma0;
	

	tux0=P2[i].ux0;						// x-directional initial velocity
	tuy0=P2[i].uy0;						// y-directional initial velocity
	tuz0=P2[i].uz0;						// z-directional initial velocity

	//sc = ts0 + tuz0*t_dt*(-1/(H-h));

	dux_dt=sqrt(KH/Tu)*GaussianRand(&ss, mu, stdv)*sqrt(1-Ru*Ru);			// x-directional acceleration
	duy_dt=sqrt(KH/Tu)*GaussianRand(&ss, mu, stdv)*sqrt(1-Rv*Rv);			// y-directional acceleration
	//duz_dt=sqrt(KV/Tw)*GaussianRand(&ss, mu, stdv)*sqrt(1-Rw*Rw);			// z-directional acceleration

	//dux_dt=0.0000003*GaussianRand(&ss, mu, stdv)*sqrt(1-Ru*Ru);			// x-directional acceleration
	//duy_dt=0.0000003*GaussianRand(&ss, mu, stdv)*sqrt(1-Rv*Rv);			// y-directional acceleration
	// duz_dt=0.0000001*GaussianRand(&ss, mu, stdv)*sqrt(1-Rw*Rw);			// z-directional acceleration

	//dux_dt=P1[i].sigu*0.1*GaussianRand(&ss, mu, stdv)*sqrt(1-Ru*Ru);			// x-directional acceleration
	//duy_dt=P1[i].sigv*0.1*GaussianRand(&ss, mu, stdv)*sqrt(1-Rv*Rv);			// y-directional acceleration
	//duz_dt=0.0000001*GaussianRand(&ss, mu, stdv)*sqrt(1-Rw*Rw);			// z-directional acceleration


	//printf("KH = %1.12f,  sig_u = %1.12f \n",sqrt(KH/Tu), P1[i].sigu);

	uxc=tux0*Ru+dux_dt;										// correct x-directional velocity
	uyc=tuy0*Rv+duy_dt;										// correct y-directional velocity
	//uzc=(tuz0*Rw/ts0+duz_dt/ts0+Tw*(1-Rw)*(-1/(H-h)))*sc;
	
	uzc=Rw*(tuz0/P1[i].sigw)+GaussianRand(&ss, mu, stdv)*sqrt(1-Rw*Rw)+Tw*(1-Rw)*P1[i].dsigw;
	uzc=uzc*(P1[i].sigw+tuz0*t_dt*P1[i].dsigw);


	xc=tx0+(xwind+uxc)*(t_dt)*(p_type_i>0);												// correct x-directional position
	yc=ty0+(ywind+uyc)*(t_dt)*(p_type_i>0);												// correct Y-directional position
	zc=tz0+(zwind+uzc)*(t_dt)*(p_type_i>0);	
	zc=tz0;											// correct Z-directional position

	P1[i].x=xc;															// update x-directional position
	P1[i].y=yc;															// update y-directional position
	P1[i].z=zc;															// update z-directional position
	P1[i].sigma=sc;

	P1[i].ux=uxc;														// update x-directional velocity
	P1[i].uy=uyc;														// update y-directional velocity
	P1[i].uz=uzc;														// update z-directional velocity

	//printf("%f  %f  %f\n",P2[i].sigma0, (H-P2[i].z0)/(H-h), P1[i].sigma);
	//printf("%f\n",P1[i].sigw);
	

}

__global__ void KERNEL_time_update_Dispersion_1(const Real tdt, Real tt, Real tend, part1*P1,part2*P2)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;

	// if(i>=k_num_part2) return;
	// if(P1[i].i_type!=inout) return;

	unsigned int seed = i;
	curandState ss;
	curand_init(seed, 0, 0, &ss);


	if(i>=k_num_part2) return;
	//if(P1[i].p_type==0) return;
	if(P1[i].i_type==3) return;

	Real tx0,ty0,tz0,ts0,xc,yc,zc,sc;									// position
	Real tux0,tuy0,tuz0,uxc,uyc,uzc;						// velocity
	Real tux,tuy,tuz;														// velocity
	Real dux_dt,duy_dt,duz_dt;									// accleration (time derivative of velocity)

	Real Tu = 0.0000001;
	Real Tv = 0.0000001;
	Real Tw = 0.0000001;

	// Tu=10000;
	// Tv=10000;
	// Tw=10000;

	Real KH, KV;
	
	Real t_dt=tdt;

	Real Ru = exp(-t_dt/Tu);
	Real Rv = exp(-t_dt/Tv);
	Real Rw = exp(-t_dt/Tw);


	Real xwind, ywind, zwind;

	xwind = 7;
	ywind = 0;
	zwind = 0;

	//printf("sig_U = %f\n", sqrt(KH/Tu));
	//printf("sig_W = %f\n", sqrt(KV/Tw));

	// xwind = 1.0;
	// ywind = 0.3*sin(PI*3*tt/tend);
	// zwind = 0.0;

	Real mu = 0.0;
	Real stdv = 1;


	int_t buffer_type=P1[i].buffer_type;
	int_t p_type_i=P1[i].p_type;


	tx0=P2[i].x0;														// x-directional initial position
	ty0=P2[i].y0;														// x-directional initial position
	tz0=P2[i].z0;														// x-directional initial position
	ts0=P2[i].sigma0;
	

	tux0=P2[i].ux0;						// x-directional initial velocity
	tuy0=P2[i].uy0;						// y-directional initial velocity
	tuz0=P2[i].uz0;						// z-directional initial velocity


	// Real Ru = 0;
	// Real Rv = 0;
	// Real Rw = 0;

	dux_dt=0.5*GaussianRand(&ss, mu, stdv)*sqrt(1-Ru*Ru);			// x-directional acceleration
	duy_dt=0.5*GaussianRand(&ss, mu, stdv)*sqrt(1-Rv*Rv);			// y-directional acceleration
	duz_dt=0.5*GaussianRand(&ss, mu, stdv)*sqrt(1-Rw*Rw);			// z-directional acceleration

	uxc=tux0*Ru+dux_dt;										// correct x-directional velocity
	uyc=tuy0*Rv+duy_dt;										// correct y-directional velocity
	uzc=tuz0*Rw+duz_dt;	


	// dux_dt=-tux0*t_dt/Tu+0.005*GaussianRand(&ss, mu, stdv)*sqrt(2*t_dt/Tu);			// x-directional acceleration
	// duy_dt=-tuy0*t_dt/Tv+0.005*GaussianRand(&ss, mu, stdv)*sqrt(2*t_dt/Tv);			// y-directional acceleration
	// duz_dt=-tuz0*t_dt/Tw+0.005*GaussianRand(&ss, mu, stdv)*sqrt(2*t_dt/Tw);			// z-directional acceleration


	// uxc=tux0+dux_dt;										// correct x-directional velocity
	// uyc=tuy0+duy_dt;										// correct y-directional velocity
	// uzc=tuz0+duz_dt;	


	xc=tx0+(xwind+uxc)*(t_dt)*(p_type_i>0);												// correct x-directional position
	yc=ty0+(ywind+uyc)*(t_dt)*(p_type_i>0);												// correct Y-directional position
	zc=tz0+(zwind+uzc)*(t_dt)*(p_type_i>0);	
	//zc=tz0;											// correct Z-directional position

	P1[i].x=xc;															// update x-directional position
	P1[i].y=yc;															// update y-directional position
	P1[i].z=zc;															// update z-directional position
	P1[i].sigma=sc;

	P1[i].ux=uxc;														// update x-directional velocity
	P1[i].uy=uyc;														// update y-directional velocity
	P1[i].uz=uzc;														// update z-directional velocity

	//printf("%f  %f  %f\n",P2[i].sigma0, (H-P2[i].z0)/(H-h), P1[i].sigma);
	//printf("%f\n",P1[i].sigw);
	

}

__global__ void KERNEL_time_update_CFD(const Real tdt, Real tt, Real tend, part1*P1, part2*P2, cfd_mesh* dev_cfd, Real xmin, Real xmax, Real xspan, Real ymin, Real ymax, Real yspan)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;


	unsigned long long seed;
	curandState ss;
	double tmp;

	if (P1[i].seed<1) {
		P1[i].seed=i;
		seed=i;
	}
	else{
		seed = P1[i].seed;
		seed = seed*3+36893211;
		seed = seed%73782322;
		P1[i].seed = seed;
	}

	curand_init(seed, 11, 13, &ss);

	if(i>=k_num_part2) return;
	if(P1[i].i_type==3) return;

	Real tx0,ty0,tz0,ts0,xc,yc,zc,sc;									// position
	Real tux0,tuy0,tuz0,uxc,uyc,uzc;						// velocity
	Real tux,tuy,tuz;														// velocity
	Real dux_dt,duy_dt,duz_dt;									// accleration (time derivative of velocity)

	Real k_turb, e_turb, yplus;
	Real xwind, ywind, zwind;

	tx0=P2[i].x0;														// x-directional initial position
	ty0=P2[i].y0;														// x-directional initial position
	tz0=P2[i].z0;														// x-directional initial position
	ts0=P2[i].sigma0;
	
	tux0=P2[i].ux0;						// x-directional initial velocity
	tuy0=P2[i].uy0;						// y-directional initial velocity
	tuz0=P2[i].uz0;						// z-directional initial velocity

	int numx = round((xmax-xmin)/xspan);
	int numy = round((ymax-ymin)/yspan);

	int xidx;
	int yidx;

	double tmpUL_u, tmpUR_u, tmpDL_u, tmpDR_u;
	double tmpUL_v, tmpUR_v, tmpDL_v, tmpDR_v;
	double tmpUL_k_turb, tmpUR_k_turb, tmpDL_k_turb, tmpDR_k_turb;
	double tmpUL_e_turb, tmpUR_e_turb, tmpDL_e_turb, tmpDR_e_turb;
	double ratio_r, ratio_l, ratio_u, ratio_d;
	int_t idx_U, idx_D, idx_R, idx_L, idx_CEN;

	xidx = floor((tx0-xmin)/(xspan)+0.00001*SIZ);
	if (xidx==round(xmax/xspan)) xidx = round(xmax/xspan)-1;
	yidx = floor((ty0-ymin)/(yspan)+0.00001*SIZ);
	if (yidx==round(ymax/yspan)) yidx = round(ymax/yspan)-1;

	//printf("(%f, %f), (x0, y0) = %f, %f\n", float(xidx), float(yidx), tx0, ty0);

	//printf("(%d, %d) ", xidx, yidx);
	//printf("tx0 = %f\n",tx0);
	// printf("yidx = %d\n",yidx);

	// if(tx0-float(xidx*xspan)<-1e-7){
	// 	printf("(%d, %d)\n", xidx, yidx);
	// 	printf("x = %f, xleft = %f, err = %f\n", tx0, float(xidx*xspan), float(xidx*xspan)-tx0);
	// }
	// if(tx0-float((xidx+1)*xspan)>1e-7){
	// 	printf("(%d, %d)\n", xidx, yidx);
	// 	printf("x = %f, xright = %f, err = %f\n", tx0, float((xidx+1)*xspan), tx0-float((xidx+1)*xspan));
	// }
	// if(ty0-float(yidx*yspan)<-1e-7){
	// 	printf("(%d, %d)\n", xidx, yidx);
	// 	printf("y = %f, ydown = %f, err = %f\n", ty0, float(yidx*yspan), float(yidx*yspan)-ty0);
	// }
	// if(ty0-float((yidx+1)*yspan)>1e-7){
	// 	printf("(%d, %d)\n", xidx, yidx);
	// 	printf("y = %f, yup = %f, err = %f\n", ty0, float((yidx+1)*yspan), float((yidx+1)*yspan)-ty0);
	// }
	

	// if(tx0<float(xidx*xspan)||tx0>float((xidx+1)*xspan)||ty0<float(yidx*yspan)||ty0>float((yidx+1)*yspan)){
	// 	printf("(x,y) = (%1.4f, %1.4f), X = (%1.4f ~ %1.4f) Y = (%1.4f ~ %1.4f)\n, idx = (%d, %d)\n", tx0, ty0, float(xidx*xspan), float((xidx+1)*xspan), float(yidx*yspan),float((yidx+1)*yspan), xidx, yidx);
	// }
	// printf("(x) = (%f ~ %f), (y) = (%f ~ %f)\n", float(xidx*xspan), float((xidx+1)*xspan), float(yidx*yspan),float((yidx+1)*yspan));

	if(tx0>=(xidx+0.5)*xspan){
		if(ty0>=(yidx+0.5)*yspan){

			idx_R = (xidx+1)*numy+yidx;
			idx_U = (xidx)*numy+yidx+1;
			idx_CEN = (xidx)*numy+yidx;

			if(abs(dev_cfd[idx_U].u)<1e-9||xidx<0||xidx>=numx||yidx<0||yidx>=numy) idx_U = idx_CEN;
			if(abs(dev_cfd[idx_R].u)<1e-9||xidx<0||xidx>=numx||yidx<0||yidx>=numy) idx_R = idx_CEN;

			tmpUL_u = (dev_cfd[idx_U].u + dev_cfd[idx_CEN].u)/2;
			tmpUR_u = (dev_cfd[idx_R].u + dev_cfd[idx_U].u)/2;
			tmpDL_u = dev_cfd[idx_CEN].u;
			tmpDR_u = (dev_cfd[idx_R].u + dev_cfd[idx_CEN].u)/2;

			tmpUL_v = (dev_cfd[idx_U].v + dev_cfd[idx_CEN].v)/2;
			tmpUR_v = (dev_cfd[idx_R].v + dev_cfd[idx_U].v)/2;
			tmpDL_v = dev_cfd[idx_CEN].v;
			tmpDR_v = (dev_cfd[idx_R].v + dev_cfd[idx_CEN].v)/2;

			tmpUL_k_turb = (dev_cfd[idx_U].k_turb + dev_cfd[idx_CEN].k_turb)/2;
			tmpUR_k_turb = (dev_cfd[idx_R].k_turb + dev_cfd[idx_U].k_turb)/2;
			tmpDL_k_turb = dev_cfd[idx_CEN].k_turb;
			tmpDR_k_turb = (dev_cfd[idx_R].k_turb + dev_cfd[idx_CEN].k_turb)/2;

			tmpUL_e_turb = (dev_cfd[idx_U].e_turb + dev_cfd[idx_CEN].e_turb)/2;
			tmpUR_e_turb = (dev_cfd[idx_R].e_turb + dev_cfd[idx_U].e_turb)/2;
			tmpDL_e_turb = dev_cfd[idx_CEN].e_turb;
			tmpDR_e_turb = (dev_cfd[idx_R].e_turb + dev_cfd[idx_CEN].e_turb)/2;

			ratio_l = (tx0-(xidx+0.5)*xspan)/(xspan/2);
			ratio_r = 1-ratio_l;
			ratio_u = (ty0-(yidx+0.5)*yspan)/(yspan/2);
			ratio_d = 1-ratio_u;

			xwind = tmpUL_u*ratio_r*ratio_d + tmpUR_u*ratio_l*ratio_d + tmpDL_u*ratio_r*ratio_u + tmpDR_u*ratio_l*ratio_u;
			ywind = tmpUL_v*ratio_r*ratio_d + tmpUR_v*ratio_l*ratio_d + tmpDL_v*ratio_r*ratio_u + tmpDR_v*ratio_l*ratio_u;
			k_turb = tmpUL_k_turb*ratio_r*ratio_d + tmpUR_k_turb*ratio_l*ratio_d + tmpDL_k_turb*ratio_r*ratio_u + tmpDR_k_turb*ratio_l*ratio_u;
			e_turb = tmpUL_e_turb*ratio_r*ratio_d + tmpUR_e_turb*ratio_l*ratio_d + tmpDL_e_turb*ratio_r*ratio_u + tmpDR_e_turb*ratio_l*ratio_u;

		}
		else{
			idx_R = (xidx+1)*numy+yidx;
			idx_D = (xidx)*numy+yidx-1;
			idx_CEN = (xidx)*numy+yidx;

			if(abs(dev_cfd[idx_D].u)<1e-9||xidx<0||xidx>=numx||yidx<0||yidx>=numy) idx_D = idx_CEN;
			if(abs(dev_cfd[idx_R].u)<1e-9||xidx<0||xidx>=numx||yidx<0||yidx>=numy) idx_R = idx_CEN;

			tmpUL_u = dev_cfd[idx_CEN].u;
			tmpUR_u = (dev_cfd[idx_R].u + dev_cfd[idx_CEN].u)/2;
			tmpDL_u = (dev_cfd[idx_D].u + dev_cfd[idx_CEN].u)/2;
			tmpDR_u = (dev_cfd[idx_R].u + dev_cfd[idx_D].u)/2;

			tmpUL_v = dev_cfd[idx_CEN].v;
			tmpUR_v = (dev_cfd[idx_R].v + dev_cfd[idx_CEN].v)/2;
			tmpDL_v = (dev_cfd[idx_D].v + dev_cfd[idx_CEN].v)/2;
			tmpDR_v = (dev_cfd[idx_R].v + dev_cfd[idx_D].v)/2;

			tmpUL_k_turb = dev_cfd[idx_CEN].k_turb;
			tmpUR_k_turb = (dev_cfd[idx_R].k_turb + dev_cfd[idx_CEN].k_turb)/2;
			tmpDL_k_turb = (dev_cfd[idx_D].k_turb + dev_cfd[idx_CEN].k_turb)/2;
			tmpDR_k_turb = (dev_cfd[idx_R].k_turb + dev_cfd[idx_D].k_turb)/2;

			tmpUL_e_turb = dev_cfd[idx_CEN].e_turb;
			tmpUR_e_turb = (dev_cfd[idx_R].e_turb + dev_cfd[idx_CEN].e_turb)/2;
			tmpDL_e_turb = (dev_cfd[idx_D].e_turb + dev_cfd[idx_CEN].e_turb)/2;
			tmpDR_e_turb = (dev_cfd[idx_R].e_turb + dev_cfd[idx_D].e_turb)/2;

			ratio_l = (tx0-(xidx+0.5)*xspan)/(xspan/2);
			ratio_r = 1-ratio_l;
			ratio_u = (ty0-(yidx)*yspan)/(yspan/2);
			ratio_d = 1-ratio_u;

			xwind = tmpUL_u*ratio_r*ratio_d + tmpUR_u*ratio_l*ratio_d + tmpDL_u*ratio_r*ratio_u + tmpDR_u*ratio_l*ratio_u;
			ywind = tmpUL_v*ratio_r*ratio_d + tmpUR_v*ratio_l*ratio_d + tmpDL_v*ratio_r*ratio_u + tmpDR_v*ratio_l*ratio_u;
			k_turb = tmpUL_k_turb*ratio_r*ratio_d + tmpUR_k_turb*ratio_l*ratio_d + tmpDL_k_turb*ratio_r*ratio_u + tmpDR_k_turb*ratio_l*ratio_u;
			e_turb = tmpUL_e_turb*ratio_r*ratio_d + tmpUR_e_turb*ratio_l*ratio_d + tmpDL_e_turb*ratio_r*ratio_u + tmpDR_e_turb*ratio_l*ratio_u;
		}
	}
	else{
		if(ty0>=(yidx+0.5)*yspan){

			idx_L = (xidx-1)*numy+yidx;
			idx_U = (xidx)*numy+yidx+1;
			idx_CEN = (xidx)*numy+yidx;

			if(abs(dev_cfd[idx_U].u)<1e-9||xidx<0||xidx>=numx||yidx<0||yidx>=numy) idx_U = idx_CEN;
			if(abs(dev_cfd[idx_L].u)<1e-9||xidx<0||xidx>=numx||yidx<0||yidx>=numy) idx_L = idx_CEN;

			tmpUL_u = (dev_cfd[idx_U].u + dev_cfd[idx_L].u)/2;
			tmpUR_u = (dev_cfd[idx_CEN].u + dev_cfd[idx_U].u)/2;
			tmpDL_u = (dev_cfd[idx_CEN].u + dev_cfd[idx_L].u)/2;
			tmpDR_u = dev_cfd[idx_CEN].u;

			tmpUL_v = (dev_cfd[idx_U].v + dev_cfd[idx_L].v)/2;
			tmpUR_v = (dev_cfd[idx_CEN].v + dev_cfd[idx_U].v)/2;
			tmpDL_v = (dev_cfd[idx_CEN].v + dev_cfd[idx_L].v)/2;
			tmpDR_v = dev_cfd[idx_CEN].v;

			tmpUL_k_turb = (dev_cfd[idx_U].k_turb + dev_cfd[idx_L].k_turb)/2;
			tmpUR_k_turb = (dev_cfd[idx_CEN].k_turb + dev_cfd[idx_U].k_turb)/2;
			tmpDL_k_turb = (dev_cfd[idx_CEN].k_turb + dev_cfd[idx_L].k_turb)/2;
			tmpDR_k_turb = dev_cfd[idx_CEN].k_turb;

			tmpUL_e_turb = (dev_cfd[idx_U].e_turb + dev_cfd[idx_L].e_turb)/2;
			tmpUR_e_turb = (dev_cfd[idx_CEN].e_turb + dev_cfd[idx_U].e_turb)/2;
			tmpDL_e_turb = (dev_cfd[idx_CEN].e_turb + dev_cfd[idx_L].e_turb)/2;
			tmpDR_e_turb = dev_cfd[idx_CEN].e_turb;

			ratio_l = (tx0-(xidx)*xspan)/(xspan/2);
			ratio_r = 1-ratio_l;
			ratio_u = (ty0-(yidx+0.5)*yspan)/(yspan/2);
			ratio_d = 1-ratio_u;

			xwind = tmpUL_u*ratio_r*ratio_d + tmpUR_u*ratio_l*ratio_d + tmpDL_u*ratio_r*ratio_u + tmpDR_u*ratio_l*ratio_u;
			ywind = tmpUL_v*ratio_r*ratio_d + tmpUR_v*ratio_l*ratio_d + tmpDL_v*ratio_r*ratio_u + tmpDR_v*ratio_l*ratio_u;
			k_turb = tmpUL_k_turb*ratio_r*ratio_d + tmpUR_k_turb*ratio_l*ratio_d + tmpDL_k_turb*ratio_r*ratio_u + tmpDR_k_turb*ratio_l*ratio_u;
			e_turb = tmpUL_e_turb*ratio_r*ratio_d + tmpUR_e_turb*ratio_l*ratio_d + tmpDL_e_turb*ratio_r*ratio_u + tmpDR_e_turb*ratio_l*ratio_u;

		}
		else{

			idx_L = (xidx-1)*numy+yidx;
			idx_D = (xidx)*numy+yidx-1;
			idx_CEN = (xidx)*numy+yidx;

			if(abs(dev_cfd[idx_D].u)<1e-9||xidx<0||xidx>=numx||yidx<0||yidx>=numy) idx_D = idx_CEN;
			if(abs(dev_cfd[idx_L].u)<1e-9||xidx<0||xidx>=numx||yidx<0||yidx>=numy) idx_L = idx_CEN;

			tmpUL_u = (dev_cfd[idx_CEN].u + dev_cfd[idx_L].u)/2;
			tmpUR_u = dev_cfd[idx_CEN].u;
			tmpDL_u = (dev_cfd[idx_D].u + dev_cfd[idx_L].u)/2;
			tmpDR_u = (dev_cfd[idx_D].u + dev_cfd[idx_CEN].u)/2;

			tmpUL_v = (dev_cfd[idx_CEN].v + dev_cfd[idx_L].v)/2;
			tmpUR_v = dev_cfd[idx_CEN].v;
			tmpDL_v = (dev_cfd[idx_D].v + dev_cfd[idx_L].v)/2;
			tmpDR_v = (dev_cfd[idx_D].v + dev_cfd[idx_CEN].v)/2;

			tmpUL_k_turb = (dev_cfd[idx_CEN].k_turb + dev_cfd[idx_L].k_turb)/2;
			tmpUR_k_turb = dev_cfd[idx_CEN].k_turb;
			tmpDL_k_turb = (dev_cfd[idx_D].k_turb + dev_cfd[idx_L].k_turb)/2;
			tmpDR_k_turb = (dev_cfd[idx_D].k_turb + dev_cfd[idx_CEN].k_turb)/2;

			tmpUL_e_turb = (dev_cfd[idx_CEN].e_turb + dev_cfd[idx_L].e_turb)/2;
			tmpUR_e_turb = dev_cfd[idx_CEN].e_turb;
			tmpDL_e_turb = (dev_cfd[idx_D].e_turb + dev_cfd[idx_L].e_turb)/2;
			tmpDR_e_turb = (dev_cfd[idx_D].e_turb + dev_cfd[idx_CEN].e_turb)/2;

			ratio_l = (tx0-(xidx)*xspan)/(xspan/2);
			ratio_r = 1-ratio_l;
			ratio_u = (ty0-(yidx)*yspan)/(yspan/2);
			ratio_d = 1-ratio_u;

			xwind = tmpUL_u*ratio_r*ratio_d + tmpUR_u*ratio_l*ratio_d + tmpDL_u*ratio_r*ratio_u + tmpDR_u*ratio_l*ratio_u;
			ywind = tmpUL_v*ratio_r*ratio_d + tmpUR_v*ratio_l*ratio_d + tmpDL_v*ratio_r*ratio_u + tmpDR_v*ratio_l*ratio_u;
			k_turb = tmpUL_k_turb*ratio_r*ratio_d + tmpUR_k_turb*ratio_l*ratio_d + tmpDL_k_turb*ratio_r*ratio_u + tmpDR_k_turb*ratio_l*ratio_u;
			e_turb = tmpUL_e_turb*ratio_r*ratio_d + tmpUR_e_turb*ratio_l*ratio_d + tmpDL_e_turb*ratio_r*ratio_u + tmpDR_e_turb*ratio_l*ratio_u;

		}
	}
	

	// tmpUL = (dev_cfd[(xidx-1)*numy+yidx].u + dev_cfd[xidx*numy+yidx+1].u)/2
	// tmpUR = (dev_cfd[(xidx+1)*numy+yidx].u + dev_cfd[xidx*numy+yidx+1].u)/2
	// tmpDL = (dev_cfd[(xidx-1)*numy+yidx].u + dev_cfd[xidx*numy+yidx-1].u)/2
	// tmpDR = (dev_cfd[(xidx+1)*numy+yidx].u + dev_cfd[xidx*numy+yidx-1].u)/2

	// ratio_l = (tx0-xidx*xspan)/xspan;
	// ratio_r = 1-ratio_l;
	// ratio_u = (ty0-yidx*yspan)/yspan;
	// ratio_d = 1-ratio_u;

	// xwind = tmpUL*ratio_r*ratio_d + tmpUR*ratio_l*ratio_d + tmpDL*ratio_r*ratio_u + tmpDR*ratio_l*ratio_u;

	// tmpUL = (dev_cfd[(xidx-1)*numy+yidx].v + dev_cfd[xidx*numy+yidx+1].v)/2
	// tmpUR = (dev_cfd[(xidx+1)*numy+yidx].v + dev_cfd[xidx*numy+yidx+1].v)/2
	// tmpDL = (dev_cfd[(xidx-1)*numy+yidx].v + dev_cfd[xidx*numy+yidx-1].v)/2
	// tmpDR = (dev_cfd[(xidx+1)*numy+yidx].v + dev_cfd[xidx*numy+yidx-1].v)/2

	// ratio_l = (tx0-xidx*xspan)/xspan;
	// ratio_r = 1-ratio_l;
	// ratio_u = (ty0-yidx*yspan)/yspan;
	// ratio_d = 1-ratio_u;

	// ywind = tmpUL*ratio_r*ratio_d + tmpUR*ratio_l*ratio_d + tmpDL*ratio_r*ratio_u + tmpDR*ratio_l*ratio_u;

	// tmpUL = (dev_cfd[(xidx-1)*numy+yidx].k_turb + dev_cfd[xidx*numy+yidx+1].k_turb)/2
	// tmpUR = (dev_cfd[(xidx+1)*numy+yidx].k_turb + dev_cfd[xidx*numy+yidx+1].k_turb)/2
	// tmpDL = (dev_cfd[(xidx-1)*numy+yidx].k_turb + dev_cfd[xidx*numy+yidx-1].k_turb)/2
	// tmpDR = (dev_cfd[(xidx+1)*numy+yidx].k_turb + dev_cfd[xidx*numy+yidx-1].k_turb)/2

	// ratio_l = (tx0-xidx*xspan)/xspan;
	// ratio_r = 1-ratio_l;
	// ratio_u = (ty0-yidx*yspan)/yspan;
	// ratio_d = 1-ratio_u;

	// k_turb = tmpUL*ratio_r*ratio_d + tmpUR*ratio_l*ratio_d + tmpDL*ratio_r*ratio_u + tmpDR*ratio_l*ratio_u;

	// tmpUL = (dev_cfd[(xidx-1)*numy+yidx].e_turb + dev_cfd[xidx*numy+yidx+1].e_turb)/2
	// tmpUR = (dev_cfd[(xidx+1)*numy+yidx].e_turb + dev_cfd[xidx*numy+yidx+1].e_turb)/2
	// tmpDL = (dev_cfd[(xidx-1)*numy+yidx].e_turb + dev_cfd[xidx*numy+yidx-1].e_turb)/2
	// tmpDR = (dev_cfd[(xidx+1)*numy+yidx].e_turb + dev_cfd[xidx*numy+yidx-1].e_turb)/2

	// ratio_l = (tx0-xidx*xspan)/xspan;
	// ratio_r = 1-ratio_l;
	// ratio_u = (ty0-yidx*yspan)/yspan;
	// ratio_d = 1-ratio_u;

	// e_turb = tmpUL*ratio_r*ratio_d + tmpUR*ratio_l*ratio_d + tmpDL*ratio_r*ratio_u + tmpDR*ratio_l*ratio_u;
	




	// xwind = dev_cfd[xidx*numy+yidx].u;
	// ywind = dev_cfd[xidx*numy+yidx].v;

	// // xwind = 0.3;
	// // ywind = 0;

	// k_turb = dev_cfd[xidx*numy+yidx].k_turb;
	// e_turb = dev_cfd[xidx*numy+yidx].e_turb;
	yplus = dev_cfd[xidx*numy+yidx].yplus;

	zwind = 0;


	Real C0 = 10.0;

	Real Sigvel = sqrt(2*k_turb/3);

	Real Tu = 1/(0.5+0.75*C0)*(k_turb/(e_turb+1e-10));
	Real Tv = 1/(0.5+0.75*C0)*(k_turb/(e_turb+1e-10));
	Real Tw = 1/(0.5+0.75*C0)*(k_turb/(e_turb+1e-10));

	// Real Tu = 2*Sigvel*Sigvel/C0/(e_turb+1e-10);
	// Real Tv = 2*Sigvel*Sigvel/C0/(e_turb+1e-10);
	// Real Tw = 2*Sigvel*Sigvel/C0/(e_turb+1e-10);

	// printf("xidx = %d, yidx = %d, xwind = %f, ywind = %f\n", xidx, yidx, xwind, ywind);
	// printf("k_turb = %f, e_turb = %f\n", k_turb, e_turb);
	//printf("Time scale = %f\n", Tu);
	
	Real KH, KV;
	
	Real t_dt=tdt;

	Real Ru = exp(-t_dt/Tu);
	Real Rv = exp(-t_dt/Tv);
	Real Rw = exp(-t_dt/Tw);

	Real mu = 0.0;
	Real stdv = 1;

	int_t buffer_type=P1[i].buffer_type;
	int_t p_type_i=P1[i].p_type;

	// Real Ru = 0;
	// Real Rv = 0;
	// Real Rw = 0;


	//printf("sig = %f\n", Sigvel);

	// dux_dt=Sigvel*GaussianRand(&ss, mu, stdv)*sqrt(1-Ru*Ru);			// x-directional acceleration
	// duy_dt=Sigvel*GaussianRand(&ss, mu, stdv)*sqrt(1-Rv*Rv);			// y-directional acceleration
	// duz_dt=Sigvel*GaussianRand(&ss, mu, stdv)*sqrt(1-Rw*Rw);			// z-directional acceleration

	// uxc=tux0*Ru+dux_dt;										// correct x-directional velocity
	// uyc=tuy0*Rv+duy_dt;										// correct y-directional velocity
	// uzc=tuz0*Rw+duz_dt;	


	dux_dt=-tux0*t_dt/Tu+Sigvel*GaussianRand(&ss, mu, stdv)*sqrt(C0*e_turb);			// x-directional acceleration
	duy_dt=-tuy0*t_dt/Tv+Sigvel*GaussianRand(&ss, mu, stdv)*sqrt(C0*e_turb);			// y-directional acceleration
	duz_dt=-tuz0*t_dt/Tw+Sigvel*GaussianRand(&ss, mu, stdv)*sqrt(C0*e_turb);			// z-directional acceleration

	uxc=tux0+dux_dt;										// correct x-directional velocity
	uyc=tuy0+duy_dt;										// correct y-directional velocity
	uzc=tuz0+duz_dt;	

	// dux_dt=Sigvel*curand_normal(&ss)*sqrt(1-Ru*Ru);			// x-directional acceleration
	// duy_dt=Sigvel*curand_normal(&ss)*sqrt(1-Rv*Rv);			// y-directional acceleration
	// duz_dt=Sigvel*curand_normal(&ss)*sqrt(1-Rw*Rw);			// z-directional acceleration



	// dux_dt=-tux0*t_dt/Tu+0.005*GaussianRand(&ss, mu, stdv)*sqrt(2*t_dt/Tu);			// x-directional acceleration
	// duy_dt=-tuy0*t_dt/Tv+0.005*GaussianRand(&ss, mu, stdv)*sqrt(2*t_dt/Tv);			// y-directional acceleration
	// duz_dt=-tuz0*t_dt/Tw+0.005*GaussianRand(&ss, mu, stdv)*sqrt(2*t_dt/Tw);			// z-directional acceleration


	// uxc=tux0+dux_dt;										// correct x-directional velocity
	// uyc=tuy0+duy_dt;										// correct y-directional velocity
	// uzc=tuz0+duz_dt;	


	xc=tx0+(xwind+uxc)*(t_dt);												// correct x-directional position
	yc=ty0+(ywind+uyc)*(t_dt);												// correct Y-directional position
	zc=tz0+(zwind+uzc)*(t_dt)*(p_type_i>0);	
	//zc=tz0;											// correct Z-directional position

	P1[i].x=xc;															// update x-directional position
	P1[i].y=yc;															// update y-directional position
	P1[i].z=zc;															// update z-directional position
	P1[i].sigma=sc;

	P1[i].ux=uxc;														// update x-directional velocity
	P1[i].uy=uyc;														// update y-directional velocity
	P1[i].uz=uzc;														// update z-directional velocity

	P1[i].xwind = xwind;
	P1[i].ywind = ywind;
	P1[i].k_turb = k_turb;
	P1[i].e_turb = e_turb;
	P1[i].yplus = yplus;
	P1[i].Tscale = Tu;
	P1[i].Sigvel = Sigvel;

}

__global__ void KERNEL_time_update_CFD_3D(const Real tdt, Real tt, Real tend, part1*P1, part2*P2, cfd_mesh* dev_cfd, Real xmin, Real xmax, Real xspan, Real ymin, Real ymax, Real yspan, Real zmin, Real zmax, Real zspan)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;


	unsigned long long seed;
	curandState ss;
	double tmp;

	if (P1[i].seed<1) {
		P1[i].seed=i*321215+36893211;
		seed=i;
	}
	else{
		seed = P1[i].seed;
		seed = seed*3+36893211;
		seed = seed%73782322;
		P1[i].seed = seed;
	}

	curand_init(seed, 11, 13, &ss);

	if(i>=k_num_part2) return;
	if(P1[i].i_type==3) return;

	Real tx0,ty0,tz0,ts0,xc,yc,zc,sc;									// position
	Real tux0,tuy0,tuz0,uxc,uyc,uzc;						// velocity
	Real tux,tuy,tuz;														// velocity
	Real dux_dt,duy_dt,duz_dt;									// accleration (time derivative of velocity)

	Real k_turb, e_turb, yplus;
	Real xwind, ywind, zwind;

	tx0=P2[i].x0;														// x-directional initial position
	ty0=P2[i].y0;														// x-directional initial position
	tz0=P2[i].z0;														// x-directional initial position
	ts0=P2[i].sigma0;
	
	tux0=P2[i].ux0;						// x-directional initial velocity
	tuy0=P2[i].uy0;						// y-directional initial velocity
	tuz0=P2[i].uz0;						// z-directional initial velocity

	int numx = round((xmax-xmin)/xspan);
	int numy = round((ymax-ymin)/yspan);
	int numz = round((zmax-zmin)/zspan);

	int xidx, yidx, zidx;

	//  tmpXYZ; (ex. tmp101 = x-upside, y-downside, z-upside)

	// double tmp000, tmp001, tmp010, tmp011;
	// double tmp100, tmp101, tmp110, tmp111;

	double vec001, vec010, vec100;

	int xbasis, ybasis, zbasis;

	// float tmp000_u, tmp001_u, tmp010_u, tmp011_u;
	// double tmp100_u, tmp101_u, tmp110_u, tmp111_u;
	// double tmp000_v, tmp001_v, tmp010_v, tmp011_v;
	// double tmp100_v, tmp101_v, tmp110_v, tmp111_v;
	// double tmp000_w, tmp001_w, tmp010_w, tmp011_w;
	// double tmp100_w, tmp101_w, tmp110_w, tmp111_w;
	// double tmp000_k, tmp001_k, tmp010_k, tmp011_k;
	// double tmp100_k, tmp101_k, tmp110_k, tmp111_k;
	// double tmp000_e, tmp001_e, tmp010_e, tmp011_e;
	// double tmp100_e, tmp101_e, tmp110_e, tmp111_e;
	// double ratio_x, ratio_y, ratio_z;
	// int_t idx_U, idx_D, idx_R, idx_L, idx_CEN;

	xidx = floor((tx0-xmin)/(xspan)+0.00001*SIZ);
	if (xidx==round((xmax)/xspan)) xidx = round((xmax)/xspan)-1;
	if (xidx<0) xidx=0;
	yidx = floor((ty0-ymin)/(yspan)+0.00001*SIZ);
	if (yidx==round((ymax)/yspan)) yidx = round((ymax)/yspan)-1;
	if (yidx<0) yidx=0;
	zidx = floor((tz0-zmin)/(zspan)+0.00001*SIZ);
	if (zidx==round((zmax)/zspan)) zidx = round((zmax)/zspan)-1;
	if (zidx<0) zidx=0;

	//printf("(%f, %f), (x0, y0) = %f, %f\n", float(xidx), float(yidx), tx0, ty0);

	//printf("(%d, %d) ", xidx, yidx);
	//printf("tx0 = %f\n",tx0);
	// printf("yidx = %d\n",yidx);

	// if(tx0-float(xidx*xspan)<-1e-7){
	// 	printf("(%d, %d)\n", xidx, yidx);
	// 	printf("x = %f, xleft = %f, err = %f\n", tx0, float(xidx*xspan), float(xidx*xspan)-tx0);
	// }
	// if(tx0-float((xidx+1)*xspan)>1e-7){
	// 	printf("(%d, %d)\n", xidx, yidx);
	// 	printf("x = %f, xright = %f, err = %f\n", tx0, float((xidx+1)*xspan), tx0-float((xidx+1)*xspan));
	// }
	// if(ty0-float(yidx*yspan)<-1e-7){
	// 	printf("(%d, %d)\n", xidx, yidx);
	// 	printf("y = %f, ydown = %f, err = %f\n", ty0, float(yidx*yspan), float(yidx*yspan)-ty0);
	// }
	// if(ty0-float((yidx+1)*yspan)>1e-7){
	// 	printf("(%d, %d)\n", xidx, yidx);
	// 	printf("y = %f, yup = %f, err = %f\n", ty0, float((yidx+1)*yspan), float((yidx+1)*yspan)-ty0);
	// }
	

	// if(tx0<float(xidx*xspan)||tx0>float((xidx+1)*xspan)||ty0<float(yidx*yspan)||ty0>float((yidx+1)*yspan)){
	// 	printf("(x,y) = (%1.4f, %1.4f), X = (%1.4f ~ %1.4f) Y = (%1.4f ~ %1.4f)\n, idx = (%d, %d)\n", tx0, ty0, float(xidx*xspan), float((xidx+1)*xspan), float(yidx*yspan),float((yidx+1)*yspan), xidx, yidx);
	// }
	// printf("(x) = (%f ~ %f), (y) = (%f ~ %f)\n", float(xidx*xspan), float((xidx+1)*xspan), float(yidx*yspan),float((yidx+1)*yspan));

/*

	if(tx0>=(xidx+0.5)*xspan){
		if(ty0>=(yidx+0.5)*yspan){
			if(tz0>=(zidx+0.5)*zspan){ // +++

				xbasis = (tx0>(xidx+0.5)*xspan)-(tx0<(xidx+0.5)*xspan);
				ybasis = (ty0>(yidx+0.5)*yspan)-(ty0<(yidx+0.5)*yspan);
				zbasis = (tz0>(zidx+0.5)*zspan)-(tz0<(zidx+0.5)*zspan);

				vec001 = (dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].u-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].u)/2;
				vec010 = (dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].u-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].u)/2;
				vec100 = (dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].u-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].u)/2;

				xwind = dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].u +
						vec001*(tz0-(zidx+0.5)*zspan)*zbasis +
						vec010*(ty0-(yidx+0.5)*yspan)*ybasis +
						vec100*(tx0-(xidx+0.5)*xspan)*xbasis;

				vec001 = (dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].v-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].v)/2;
				vec010 = (dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].v-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].v)/2;
				vec100 = (dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].v-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].v)/2;

				ywind = dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].v +
						vec001*(tz0-(zidx+0.5)*zspan)*zbasis +
						vec010*(ty0-(yidx+0.5)*yspan)*ybasis +
						vec100*(tx0-(xidx+0.5)*xspan)*xbasis;

				vec001 = (dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].w-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].w)/2;
				vec010 = (dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].w-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].w)/2;
				vec100 = (dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].w-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].w)/2;

				zwind = dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].w +
						vec001*(tz0-(zidx+0.5)*zspan)*zbasis +
						vec010*(ty0-(yidx+0.5)*yspan)*ybasis +
						vec100*(tx0-(xidx+0.5)*xspan)*xbasis;

				vec001 = (dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].k_turb-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].k_turb)/2;
				vec010 = (dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].k_turb-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].k_turb)/2;
				vec100 = (dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].k_turb-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].k_turb)/2;

				k_turb = dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].k_turb +
						vec001*(tz0-(zidx+0.5)*zspan)*zbasis +
						vec010*(ty0-(yidx+0.5)*yspan)*ybasis +
						vec100*(tx0-(xidx+0.5)*xspan)*xbasis;

				vec001 = (dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].e_turb-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].e_turb)/2;
				vec010 = (dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].e_turb-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].e_turb)/2;
				vec100 = (dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].e_turb-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].e_turb)/2;

				e_turb = dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].e_turb +
						vec001*(tz0-(zidx+0.5)*zspan)*zbasis +
						vec010*(ty0-(yidx+0.5)*yspan)*ybasis +
						vec100*(tx0-(xidx+0.5)*xspan)*xbasis;


			}
			else{ // ++-

			}
		}
		else{
			if(tz0>=(zidx+0.5)*zspan){ // +-+

			}
			else{ // +--

			}
		}
	}
	else{
		if(ty0>=(yidx+0.5)*yspan){
			if(tz0>=(zidx+0.5)*zspan){ // -++

			}
			else{ // -+-

			}
		}
		else{
			if(tz0>=(zidx+0.5)*zspan){ // --+

			}
			else{ // ---

			}
		}
	}

*/

	// if(tx0>=(xidx+0.5)*xspan){
	// 	if(ty0>=(yidx+0.5)*yspan){

	// 		idx_R = (xidx+1)*numy+yidx;
	// 		idx_U = (xidx)*numy+yidx+1;
	// 		idx_CEN = (xidx)*numy+yidx;

	// 		if(abs(dev_cfd[idx_U].u)<1e-9||xidx<0||xidx>=numx||yidx<0||yidx>=numy) idx_U = idx_CEN;
	// 		if(abs(dev_cfd[idx_R].u)<1e-9||xidx<0||xidx>=numx||yidx<0||yidx>=numy) idx_R = idx_CEN;

	// 		tmpUL_u = (dev_cfd[idx_U].u + dev_cfd[idx_CEN].u)/2;
	// 		tmpUR_u = (dev_cfd[idx_R].u + dev_cfd[idx_U].u)/2;
	// 		tmpDL_u = dev_cfd[idx_CEN].u;
	// 		tmpDR_u = (dev_cfd[idx_R].u + dev_cfd[idx_CEN].u)/2;

	// 		tmpUL_v = (dev_cfd[idx_U].v + dev_cfd[idx_CEN].v)/2;
	// 		tmpUR_v = (dev_cfd[idx_R].v + dev_cfd[idx_U].v)/2;
	// 		tmpDL_v = dev_cfd[idx_CEN].v;
	// 		tmpDR_v = (dev_cfd[idx_R].v + dev_cfd[idx_CEN].v)/2;

	// 		tmpUL_k_turb = (dev_cfd[idx_U].k_turb + dev_cfd[idx_CEN].k_turb)/2;
	// 		tmpUR_k_turb = (dev_cfd[idx_R].k_turb + dev_cfd[idx_U].k_turb)/2;
	// 		tmpDL_k_turb = dev_cfd[idx_CEN].k_turb;
	// 		tmpDR_k_turb = (dev_cfd[idx_R].k_turb + dev_cfd[idx_CEN].k_turb)/2;

	// 		tmpUL_e_turb = (dev_cfd[idx_U].e_turb + dev_cfd[idx_CEN].e_turb)/2;
	// 		tmpUR_e_turb = (dev_cfd[idx_R].e_turb + dev_cfd[idx_U].e_turb)/2;
	// 		tmpDL_e_turb = dev_cfd[idx_CEN].e_turb;
	// 		tmpDR_e_turb = (dev_cfd[idx_R].e_turb + dev_cfd[idx_CEN].e_turb)/2;

	// 		ratio_l = (tx0-(xidx+0.5)*xspan)/(xspan/2);
	// 		ratio_r = 1-ratio_l;
	// 		ratio_u = (ty0-(yidx+0.5)*yspan)/(yspan/2);
	// 		ratio_d = 1-ratio_u;

	// 		xwind = tmpUL_u*ratio_r*ratio_d + tmpUR_u*ratio_l*ratio_d + tmpDL_u*ratio_r*ratio_u + tmpDR_u*ratio_l*ratio_u;
	// 		ywind = tmpUL_v*ratio_r*ratio_d + tmpUR_v*ratio_l*ratio_d + tmpDL_v*ratio_r*ratio_u + tmpDR_v*ratio_l*ratio_u;
	// 		k_turb = tmpUL_k_turb*ratio_r*ratio_d + tmpUR_k_turb*ratio_l*ratio_d + tmpDL_k_turb*ratio_r*ratio_u + tmpDR_k_turb*ratio_l*ratio_u;
	// 		e_turb = tmpUL_e_turb*ratio_r*ratio_d + tmpUR_e_turb*ratio_l*ratio_d + tmpDL_e_turb*ratio_r*ratio_u + tmpDR_e_turb*ratio_l*ratio_u;

	// 	}
	// 	else{
	// 		idx_R = (xidx+1)*numy+yidx;
	// 		idx_D = (xidx)*numy+yidx-1;
	// 		idx_CEN = (xidx)*numy+yidx;

	// 		if(abs(dev_cfd[idx_D].u)<1e-9||xidx<0||xidx>=numx||yidx<0||yidx>=numy) idx_D = idx_CEN;
	// 		if(abs(dev_cfd[idx_R].u)<1e-9||xidx<0||xidx>=numx||yidx<0||yidx>=numy) idx_R = idx_CEN;

	// 		tmpUL_u = dev_cfd[idx_CEN].u;
	// 		tmpUR_u = (dev_cfd[idx_R].u + dev_cfd[idx_CEN].u)/2;
	// 		tmpDL_u = (dev_cfd[idx_D].u + dev_cfd[idx_CEN].u)/2;
	// 		tmpDR_u = (dev_cfd[idx_R].u + dev_cfd[idx_D].u)/2;

	// 		tmpUL_v = dev_cfd[idx_CEN].v;
	// 		tmpUR_v = (dev_cfd[idx_R].v + dev_cfd[idx_CEN].v)/2;
	// 		tmpDL_v = (dev_cfd[idx_D].v + dev_cfd[idx_CEN].v)/2;
	// 		tmpDR_v = (dev_cfd[idx_R].v + dev_cfd[idx_D].v)/2;

	// 		tmpUL_k_turb = dev_cfd[idx_CEN].k_turb;
	// 		tmpUR_k_turb = (dev_cfd[idx_R].k_turb + dev_cfd[idx_CEN].k_turb)/2;
	// 		tmpDL_k_turb = (dev_cfd[idx_D].k_turb + dev_cfd[idx_CEN].k_turb)/2;
	// 		tmpDR_k_turb = (dev_cfd[idx_R].k_turb + dev_cfd[idx_D].k_turb)/2;

	// 		tmpUL_e_turb = dev_cfd[idx_CEN].e_turb;
	// 		tmpUR_e_turb = (dev_cfd[idx_R].e_turb + dev_cfd[idx_CEN].e_turb)/2;
	// 		tmpDL_e_turb = (dev_cfd[idx_D].e_turb + dev_cfd[idx_CEN].e_turb)/2;
	// 		tmpDR_e_turb = (dev_cfd[idx_R].e_turb + dev_cfd[idx_D].e_turb)/2;

	// 		ratio_l = (tx0-(xidx+0.5)*xspan)/(xspan/2);
	// 		ratio_r = 1-ratio_l;
	// 		ratio_u = (ty0-(yidx)*yspan)/(yspan/2);
	// 		ratio_d = 1-ratio_u;

	// 		xwind = tmpUL_u*ratio_r*ratio_d + tmpUR_u*ratio_l*ratio_d + tmpDL_u*ratio_r*ratio_u + tmpDR_u*ratio_l*ratio_u;
	// 		ywind = tmpUL_v*ratio_r*ratio_d + tmpUR_v*ratio_l*ratio_d + tmpDL_v*ratio_r*ratio_u + tmpDR_v*ratio_l*ratio_u;
	// 		k_turb = tmpUL_k_turb*ratio_r*ratio_d + tmpUR_k_turb*ratio_l*ratio_d + tmpDL_k_turb*ratio_r*ratio_u + tmpDR_k_turb*ratio_l*ratio_u;
	// 		e_turb = tmpUL_e_turb*ratio_r*ratio_d + tmpUR_e_turb*ratio_l*ratio_d + tmpDL_e_turb*ratio_r*ratio_u + tmpDR_e_turb*ratio_l*ratio_u;
	// 	}
	// }
	// else{
	// 	if(ty0>=(yidx+0.5)*yspan){

	// 		idx_L = (xidx-1)*numy+yidx;
	// 		idx_U = (xidx)*numy+yidx+1;
	// 		idx_CEN = (xidx)*numy+yidx;

	// 		if(abs(dev_cfd[idx_U].u)<1e-9||xidx<0||xidx>=numx||yidx<0||yidx>=numy) idx_U = idx_CEN;
	// 		if(abs(dev_cfd[idx_L].u)<1e-9||xidx<0||xidx>=numx||yidx<0||yidx>=numy) idx_L = idx_CEN;

	// 		tmpUL_u = (dev_cfd[idx_U].u + dev_cfd[idx_L].u)/2;
	// 		tmpUR_u = (dev_cfd[idx_CEN].u + dev_cfd[idx_U].u)/2;
	// 		tmpDL_u = (dev_cfd[idx_CEN].u + dev_cfd[idx_L].u)/2;
	// 		tmpDR_u = dev_cfd[idx_CEN].u;

	// 		tmpUL_v = (dev_cfd[idx_U].v + dev_cfd[idx_L].v)/2;
	// 		tmpUR_v = (dev_cfd[idx_CEN].v + dev_cfd[idx_U].v)/2;
	// 		tmpDL_v = (dev_cfd[idx_CEN].v + dev_cfd[idx_L].v)/2;
	// 		tmpDR_v = dev_cfd[idx_CEN].v;

	// 		tmpUL_k_turb = (dev_cfd[idx_U].k_turb + dev_cfd[idx_L].k_turb)/2;
	// 		tmpUR_k_turb = (dev_cfd[idx_CEN].k_turb + dev_cfd[idx_U].k_turb)/2;
	// 		tmpDL_k_turb = (dev_cfd[idx_CEN].k_turb + dev_cfd[idx_L].k_turb)/2;
	// 		tmpDR_k_turb = dev_cfd[idx_CEN].k_turb;

	// 		tmpUL_e_turb = (dev_cfd[idx_U].e_turb + dev_cfd[idx_L].e_turb)/2;
	// 		tmpUR_e_turb = (dev_cfd[idx_CEN].e_turb + dev_cfd[idx_U].e_turb)/2;
	// 		tmpDL_e_turb = (dev_cfd[idx_CEN].e_turb + dev_cfd[idx_L].e_turb)/2;
	// 		tmpDR_e_turb = dev_cfd[idx_CEN].e_turb;

	// 		ratio_l = (tx0-(xidx)*xspan)/(xspan/2);
	// 		ratio_r = 1-ratio_l;
	// 		ratio_u = (ty0-(yidx+0.5)*yspan)/(yspan/2);
	// 		ratio_d = 1-ratio_u;

	// 		xwind = tmpUL_u*ratio_r*ratio_d + tmpUR_u*ratio_l*ratio_d + tmpDL_u*ratio_r*ratio_u + tmpDR_u*ratio_l*ratio_u;
	// 		ywind = tmpUL_v*ratio_r*ratio_d + tmpUR_v*ratio_l*ratio_d + tmpDL_v*ratio_r*ratio_u + tmpDR_v*ratio_l*ratio_u;
	// 		k_turb = tmpUL_k_turb*ratio_r*ratio_d + tmpUR_k_turb*ratio_l*ratio_d + tmpDL_k_turb*ratio_r*ratio_u + tmpDR_k_turb*ratio_l*ratio_u;
	// 		e_turb = tmpUL_e_turb*ratio_r*ratio_d + tmpUR_e_turb*ratio_l*ratio_d + tmpDL_e_turb*ratio_r*ratio_u + tmpDR_e_turb*ratio_l*ratio_u;

	// 	}
	// 	else{

	// 		idx_L = (xidx-1)*numy+yidx;
	// 		idx_D = (xidx)*numy+yidx-1;
	// 		idx_CEN = (xidx)*numy+yidx;

	// 		if(abs(dev_cfd[idx_D].u)<1e-9||xidx<0||xidx>=numx||yidx<0||yidx>=numy) idx_D = idx_CEN;
	// 		if(abs(dev_cfd[idx_L].u)<1e-9||xidx<0||xidx>=numx||yidx<0||yidx>=numy) idx_L = idx_CEN;

	// 		tmpUL_u = (dev_cfd[idx_CEN].u + dev_cfd[idx_L].u)/2;
	// 		tmpUR_u = dev_cfd[idx_CEN].u;
	// 		tmpDL_u = (dev_cfd[idx_D].u + dev_cfd[idx_L].u)/2;
	// 		tmpDR_u = (dev_cfd[idx_D].u + dev_cfd[idx_CEN].u)/2;

	// 		tmpUL_v = (dev_cfd[idx_CEN].v + dev_cfd[idx_L].v)/2;
	// 		tmpUR_v = dev_cfd[idx_CEN].v;
	// 		tmpDL_v = (dev_cfd[idx_D].v + dev_cfd[idx_L].v)/2;
	// 		tmpDR_v = (dev_cfd[idx_D].v + dev_cfd[idx_CEN].v)/2;

	// 		tmpUL_k_turb = (dev_cfd[idx_CEN].k_turb + dev_cfd[idx_L].k_turb)/2;
	// 		tmpUR_k_turb = dev_cfd[idx_CEN].k_turb;
	// 		tmpDL_k_turb = (dev_cfd[idx_D].k_turb + dev_cfd[idx_L].k_turb)/2;
	// 		tmpDR_k_turb = (dev_cfd[idx_D].k_turb + dev_cfd[idx_CEN].k_turb)/2;

	// 		tmpUL_e_turb = (dev_cfd[idx_CEN].e_turb + dev_cfd[idx_L].e_turb)/2;
	// 		tmpUR_e_turb = dev_cfd[idx_CEN].e_turb;
	// 		tmpDL_e_turb = (dev_cfd[idx_D].e_turb + dev_cfd[idx_L].e_turb)/2;
	// 		tmpDR_e_turb = (dev_cfd[idx_D].e_turb + dev_cfd[idx_CEN].e_turb)/2;

	// 		ratio_l = (tx0-(xidx)*xspan)/(xspan/2);
	// 		ratio_r = 1-ratio_l;
	// 		ratio_u = (ty0-(yidx)*yspan)/(yspan/2);
	// 		ratio_d = 1-ratio_u;

	// 		xwind = tmpUL_u*ratio_r*ratio_d + tmpUR_u*ratio_l*ratio_d + tmpDL_u*ratio_r*ratio_u + tmpDR_u*ratio_l*ratio_u;
	// 		ywind = tmpUL_v*ratio_r*ratio_d + tmpUR_v*ratio_l*ratio_d + tmpDL_v*ratio_r*ratio_u + tmpDR_v*ratio_l*ratio_u;
	// 		k_turb = tmpUL_k_turb*ratio_r*ratio_d + tmpUR_k_turb*ratio_l*ratio_d + tmpDL_k_turb*ratio_r*ratio_u + tmpDR_k_turb*ratio_l*ratio_u;
	// 		e_turb = tmpUL_e_turb*ratio_r*ratio_d + tmpUR_e_turb*ratio_l*ratio_d + tmpDL_e_turb*ratio_r*ratio_u + tmpDR_e_turb*ratio_l*ratio_u;

	// 	}
	// }
	

	// tmpUL = (dev_cfd[(xidx-1)*numy+yidx].u + dev_cfd[xidx*numy+yidx+1].u)/2
	// tmpUR = (dev_cfd[(xidx+1)*numy+yidx].u + dev_cfd[xidx*numy+yidx+1].u)/2
	// tmpDL = (dev_cfd[(xidx-1)*numy+yidx].u + dev_cfd[xidx*numy+yidx-1].u)/2
	// tmpDR = (dev_cfd[(xidx+1)*numy+yidx].u + dev_cfd[xidx*numy+yidx-1].u)/2

	// ratio_l = (tx0-xidx*xspan)/xspan;
	// ratio_r = 1-ratio_l;
	// ratio_u = (ty0-yidx*yspan)/yspan;
	// ratio_d = 1-ratio_u;

	// xwind = tmpUL*ratio_r*ratio_d + tmpUR*ratio_l*ratio_d + tmpDL*ratio_r*ratio_u + tmpDR*ratio_l*ratio_u;

	// tmpUL = (dev_cfd[(xidx-1)*numy+yidx].v + dev_cfd[xidx*numy+yidx+1].v)/2
	// tmpUR = (dev_cfd[(xidx+1)*numy+yidx].v + dev_cfd[xidx*numy+yidx+1].v)/2
	// tmpDL = (dev_cfd[(xidx-1)*numy+yidx].v + dev_cfd[xidx*numy+yidx-1].v)/2
	// tmpDR = (dev_cfd[(xidx+1)*numy+yidx].v + dev_cfd[xidx*numy+yidx-1].v)/2

	// ratio_l = (tx0-xidx*xspan)/xspan;
	// ratio_r = 1-ratio_l;
	// ratio_u = (ty0-yidx*yspan)/yspan;
	// ratio_d = 1-ratio_u;

	// ywind = tmpUL*ratio_r*ratio_d + tmpUR*ratio_l*ratio_d + tmpDL*ratio_r*ratio_u + tmpDR*ratio_l*ratio_u;

	// tmpUL = (dev_cfd[(xidx-1)*numy+yidx].k_turb + dev_cfd[xidx*numy+yidx+1].k_turb)/2
	// tmpUR = (dev_cfd[(xidx+1)*numy+yidx].k_turb + dev_cfd[xidx*numy+yidx+1].k_turb)/2
	// tmpDL = (dev_cfd[(xidx-1)*numy+yidx].k_turb + dev_cfd[xidx*numy+yidx-1].k_turb)/2
	// tmpDR = (dev_cfd[(xidx+1)*numy+yidx].k_turb + dev_cfd[xidx*numy+yidx-1].k_turb)/2

	// ratio_l = (tx0-xidx*xspan)/xspan;
	// ratio_r = 1-ratio_l;
	// ratio_u = (ty0-yidx*yspan)/yspan;
	// ratio_d = 1-ratio_u;

	// k_turb = tmpUL*ratio_r*ratio_d + tmpUR*ratio_l*ratio_d + tmpDL*ratio_r*ratio_u + tmpDR*ratio_l*ratio_u;

	// tmpUL = (dev_cfd[(xidx-1)*numy+yidx].e_turb + dev_cfd[xidx*numy+yidx+1].e_turb)/2
	// tmpUR = (dev_cfd[(xidx+1)*numy+yidx].e_turb + dev_cfd[xidx*numy+yidx+1].e_turb)/2
	// tmpDL = (dev_cfd[(xidx-1)*numy+yidx].e_turb + dev_cfd[xidx*numy+yidx-1].e_turb)/2
	// tmpDR = (dev_cfd[(xidx+1)*numy+yidx].e_turb + dev_cfd[xidx*numy+yidx-1].e_turb)/2

	// ratio_l = (tx0-xidx*xspan)/xspan;
	// ratio_r = 1-ratio_l;
	// ratio_u = (ty0-yidx*yspan)/yspan;
	// ratio_d = 1-ratio_u;

	// e_turb = tmpUL*ratio_r*ratio_d + tmpUR*ratio_l*ratio_d + tmpDL*ratio_r*ratio_u + tmpDR*ratio_l*ratio_u;
	


	// int temidx = xidx*numy*numz+yidx*numz+zidx;

	// xwind = dev_cfd[temidx].u;
	// ywind = dev_cfd[temidx].v;
	// zwind = dev_cfd[temidx].w;


	// k_turb = dev_cfd[temidx].k_turb;
	// e_turb = dev_cfd[temidx].e_turb;
	// yplus = dev_cfd[temidx].yplus;

	xbasis = (tx0>=(xidx+0.5)*xspan)-(tx0<(xidx+0.5)*xspan);
	ybasis = (ty0>=(yidx+0.5)*yspan)-(ty0<(yidx+0.5)*yspan);
	zbasis = (tz0>=(zidx+0.5)*zspan)-(tz0<(zidx+0.5)*zspan);


	if(zidx+1*zbasis>=numz||zidx+1*zbasis<0) vec001 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].u)<1e-9) vec001 = 0; // 0-value data handling
	else vec001 = (dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].u-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].u)/2;
	
	if(yidx+1*ybasis>=numy||yidx+1*ybasis<0) vec010 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].u)<1e-9) vec010 = 0; // 0-value data handling
	else vec010 = (dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].u-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].u)/2;
	
	if(xidx+1*xbasis>=numx||xidx+1*xbasis<0) vec100 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].u)<1e-9) vec100 = 0; // 0-value data handling
	else vec100 = (dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].u-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].u)/2;

	xwind = dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].u +
			vec001*(tz0-(zidx+0.5)*zspan)*zbasis/(0.5*zspan) +
			vec010*(ty0-(yidx+0.5)*yspan)*ybasis/(0.5*yspan) +
			vec100*(tx0-(xidx+0.5)*xspan)*xbasis/(0.5*xspan);


	if(zidx+1*zbasis>=numz||zidx+1*zbasis<0) vec001 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].v)<1e-9) vec001 = 0; // 0-value data handling
	else vec001 = (dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].v-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].v)/2;
	
	if(yidx+1*ybasis>=numy||yidx+1*ybasis<0) vec010 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].v)<1e-9) vec010 = 0; // 0-value data handling
	else vec010 = (dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].v-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].v)/2;
	
	if(xidx+1*xbasis>=numx||xidx+1*xbasis<0) vec100 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].v)<1e-9) vec100 = 0; // 0-value data handling
	else vec100 = (dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].v-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].v)/2;

	ywind = dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].v +
			vec001*(tz0-(zidx+0.5)*zspan)*zbasis/(0.5*zspan) +
			vec010*(ty0-(yidx+0.5)*yspan)*ybasis/(0.5*yspan) +
			vec100*(tx0-(xidx+0.5)*xspan)*xbasis/(0.5*xspan);


	if(zidx+1*zbasis>=numz||zidx+1*zbasis<0) vec001 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].w)<1e-9) vec001 = 0; // 0-value data handling
	else vec001 = (dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].w-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].w)/2;
	
	if(yidx+1*ybasis>=numy||yidx+1*ybasis<0) vec010 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].w)<1e-9) vec010 = 0; // 0-value data handling
	else vec010 = (dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].w-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].w)/2;
	
	if(xidx+1*xbasis>=numx||xidx+1*xbasis<0) vec100 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].w)<1e-9) vec100 = 0; // 0-value data handling
	else vec100 = (dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].w-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].w)/2;

	zwind = dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].w +
			vec001*(tz0-(zidx+0.5)*zspan)*zbasis/(0.5*zspan) +
			vec010*(ty0-(yidx+0.5)*yspan)*ybasis/(0.5*yspan) +
			vec100*(tx0-(xidx+0.5)*xspan)*xbasis/(0.5*xspan);


	if(zidx+1*zbasis>=numz||zidx+1*zbasis<0) vec001 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].k_turb)<1e-9) vec001 = 0; // 0-value data handling
	else vec001 = (dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].k_turb-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].k_turb)/2;
	
	if(yidx+1*ybasis>=numy||yidx+1*ybasis<0) vec010 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].k_turb)<1e-9) vec010 = 0; // 0-value data handling
	else vec010 = (dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].k_turb-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].k_turb)/2;
	
	if(xidx+1*xbasis>=numx||xidx+1*xbasis<0) vec100 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].k_turb)<1e-9) vec100 = 0; // 0-value data handling
	else vec100 = (dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].k_turb-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].k_turb)/2;

	k_turb = dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].k_turb +
			vec001*(tz0-(zidx+0.5)*zspan)*zbasis/(0.5*zspan) +
			vec010*(ty0-(yidx+0.5)*yspan)*ybasis/(0.5*yspan) +
			vec100*(tx0-(xidx+0.5)*xspan)*xbasis/(0.5*xspan);


	if(zidx+1*zbasis>=numz||zidx+1*zbasis<0) vec001 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].e_turb)<1e-9) vec001 = 0; // 0-value data handling
	else vec001 = (dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].e_turb-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].e_turb)/2;
	
	if(yidx+1*ybasis>=numy||yidx+1*ybasis<0) vec010 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].e_turb)<1e-9) vec010 = 0; // 0-value data handling
	else vec010 = (dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].e_turb-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].e_turb)/2;
	
	if(xidx+1*xbasis>=numx||xidx+1*xbasis<0) vec100 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].e_turb)<1e-9) vec100 = 0; // 0-value data handling
	else vec100 = (dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].e_turb-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].e_turb)/2;

	e_turb = dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].e_turb +
			vec001*(tz0-(zidx+0.5)*zspan)*zbasis/(0.5*zspan) +
			vec010*(ty0-(yidx+0.5)*yspan)*ybasis/(0.5*yspan) +
			vec100*(tx0-(xidx+0.5)*xspan)*xbasis/(0.5*xspan);


	Real C0 = 1.76;

	Real Sigvel = sqrt(2*k_turb/3);

	// Real Tu = 1/(0.5+0.75*C0)*(k_turb/(e_turb+1e-10));
	// Real Tv = 1/(0.5+0.75*C0)*(k_turb/(e_turb+1e-10));
	// Real Tw = 1/(0.5+0.75*C0)*(k_turb/(e_turb+1e-10));

	Real Tu = 2*Sigvel*Sigvel/C0/(e_turb+1e-10);
	Real Tv = 2*Sigvel*Sigvel/C0/(e_turb+1e-10);
	Real Tw = 2*Sigvel*Sigvel/C0/(e_turb+1e-10);

	//printf("xidx = %d, yidx = %d, xwind = %f, ywind = %f\n", xidx, yidx, xwind, ywind);
	// printf("k_turb = %f, e_turb = %f\n", k_turb, e_turb);
	//printf("Time scale = %f\n", Tu);
	
	Real KH, KV;
	
	Real t_dt=tdt;

	Real Ru = exp(-t_dt/Tu);
	Real Rv = exp(-t_dt/Tv);
	Real Rw = exp(-t_dt/Tw);

	Real mu = 0.0;
	Real stdv = 1;

	int_t buffer_type=P1[i].buffer_type;
	int_t p_type_i=P1[i].p_type;

	// Real Ru = 0;
	// Real Rv = 0;
	// Real Rw = 0;


	//printf("sig = %f\n", Sigvel);

	dux_dt=Sigvel*GaussianRand(&ss, mu, stdv)*sqrt(1-Ru*Ru);			// x-directional acceleration
	duy_dt=Sigvel*GaussianRand(&ss, mu, stdv)*sqrt(1-Rv*Rv);			// y-directional acceleration
	duz_dt=Sigvel*GaussianRand(&ss, mu, stdv)*sqrt(1-Rw*Rw);			// z-directional acceleration

	uxc=tux0*Ru+dux_dt;										// correct x-directional velocity
	uyc=tuy0*Rv+duy_dt;										// correct y-directional velocity
	uzc=tuz0*Rw+duz_dt;	

	// dux_dt=-tux0*t_dt/Tu+Sigvel*GaussianRand(&ss, mu, stdv)*sqrt(C0*e_turb);			// x-directional acceleration
	// duy_dt=-tuy0*t_dt/Tv+Sigvel*GaussianRand(&ss, mu, stdv)*sqrt(C0*e_turb);			// y-directional acceleration
	// duz_dt=-tuz0*t_dt/Tw+Sigvel*GaussianRand(&ss, mu, stdv)*sqrt(C0*e_turb);			// z-directional acceleration

	// uxc=tux0+dux_dt;										// correct x-directional velocity
	// uyc=tuy0+duy_dt;										// correct y-directional velocity
	// uzc=tuz0+duz_dt;	

	// dux_dt=Sigvel*curand_normal(&ss)*sqrt(1-Ru*Ru);			// x-directional acceleration
	// duy_dt=Sigvel*curand_normal(&ss)*sqrt(1-Rv*Rv);			// y-directional acceleration
	// duz_dt=Sigvel*curand_normal(&ss)*sqrt(1-Rw*Rw);			// z-directional acceleration



	// dux_dt=-tux0*t_dt/Tu+0.005*GaussianRand(&ss, mu, stdv)*sqrt(2*t_dt/Tu);			// x-directional acceleration
	// duy_dt=-tuy0*t_dt/Tv+0.005*GaussianRand(&ss, mu, stdv)*sqrt(2*t_dt/Tv);			// y-directional acceleration
	// duz_dt=-tuz0*t_dt/Tw+0.005*GaussianRand(&ss, mu, stdv)*sqrt(2*t_dt/Tw);			// z-directional acceleration


	// uxc=tux0+dux_dt;										// correct x-directional velocity
	// uyc=tuy0+duy_dt;										// correct y-directional velocity
	// uzc=tuz0+duz_dt;	

	if(tx0>xmax || tx0<xmin || ty0>ymax || ty0<ymin || tz0>zmax || tz0<zmin){
		xwind = 0;
		ywind = 0;
		zwind = 0;
		uxc = 0;
		uyc = 0;
		uzc = 0;
	}

	xc=tx0+(xwind+uxc)*(t_dt);												// correct x-directional position
	yc=ty0+(ywind+uyc)*(t_dt);												// correct Y-directional position
	zc=tz0+(zwind+uzc)*(t_dt);	
	//zc=tz0;											// correct Z-directional position

	P1[i].x=xc;															// update x-directional position
	P1[i].y=yc;															// update y-directional position
	P1[i].z=zc;															// update z-directional position
	P1[i].sigma=sc;

	P1[i].ux=uxc;														// update x-directional velocity
	P1[i].uy=uyc;														// update y-directional velocity
	P1[i].uz=uzc;														// update z-directional velocity

	P1[i].uxr=uxc+xwind;
	P1[i].uyr=uyc+ywind;
	P1[i].uzr=uzc+zwind;

	P1[i].xwind = xwind;
	P1[i].ywind = ywind;
	P1[i].zwind = zwind;
	P1[i].k_turb = k_turb;
	P1[i].e_turb = e_turb;
	P1[i].yplus = yplus;
	P1[i].Tscale = Tu;
	P1[i].Sigvel = Sigvel;

}

__global__ void KERNEL_time_update_CFD_3D_back(const Real tdt, Real tt, Real tend, part1*P1, part2*P2, cfd_mesh* dev_cfd, Real xmin, Real xmax, Real xspan, Real ymin, Real ymax, Real yspan, Real zmin, Real zmax, Real zspan)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;


	unsigned long long seed;
	curandState ss;
	double tmp;

	if (P1[i].seed<1) {
		P1[i].seed=i;
		seed=i;
	}
	else{
		seed = P1[i].seed;
		seed = seed*3+36893211;
		seed = seed%73782322;
		P1[i].seed = seed;
	}

	curand_init(seed, 11, 13, &ss);

	if(i>=k_num_part2) return;
	if(P1[i].i_type==3) return;

	Real tx0,ty0,tz0,ts0,xc,yc,zc,sc;									// position
	Real tux0,tuy0,tuz0,uxc,uyc,uzc;						// velocity
	Real tux,tuy,tuz;														// velocity
	Real dux_dt,duy_dt,duz_dt;									// accleration (time derivative of velocity)

	Real k_turb, e_turb, yplus;
	Real xwind, ywind, zwind;

	tx0=P2[i].x0;														// x-directional initial position
	ty0=P2[i].y0;														// x-directional initial position
	tz0=P2[i].z0;														// x-directional initial position
	ts0=P2[i].sigma0;
	
	tux0=P2[i].ux0;						// x-directional initial velocity
	tuy0=P2[i].uy0;						// y-directional initial velocity
	tuz0=P2[i].uz0;						// z-directional initial velocity

	int numx = round((xmax-xmin)/xspan);
	int numy = round((ymax-ymin)/yspan);
	int numz = round((zmax-zmin)/zspan);

	int xidx, yidx, zidx;
	double vec001, vec010, vec100;
	int xbasis, ybasis, zbasis;


	xidx = floor((tx0-xmin)/(xspan)+0.00001*SIZ);
	if (xidx==round(xmax/xspan)) xidx = round(xmax/xspan)-1;
	if (xidx<0) xidx=0;
	yidx = floor((ty0-ymin)/(yspan)+0.00001*SIZ);
	if (yidx==round(ymax/yspan)) yidx = round(ymax/yspan)-1;
	if (yidx<0) yidx=0;
	zidx = floor((tz0-zmin)/(zspan)+0.00001*SIZ);
	if (zidx==round(zmax/zspan)) zidx = round(zmax/zspan)-1;
	if (zidx<0) zidx=0;


	xbasis = (tx0>=(xidx+0.5)*xspan)-(tx0<(xidx+0.5)*xspan);
	ybasis = (ty0>=(yidx+0.5)*yspan)-(ty0<(yidx+0.5)*yspan);
	zbasis = (tz0>=(zidx+0.5)*zspan)-(tz0<(zidx+0.5)*zspan);


	if(zidx+1*zbasis>=numz||zidx+1*zbasis<0) vec001 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].u)<1e-9) vec001 = 0; // 0-value data handling
	else vec001 = (dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].u-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].u)/2;
	
	if(yidx+1*ybasis>=numy||yidx+1*ybasis<0) vec010 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].u)<1e-9) vec010 = 0; // 0-value data handling
	else vec010 = (dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].u-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].u)/2;
	
	if(xidx+1*xbasis>=numx||xidx+1*xbasis<0) vec100 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].u)<1e-9) vec100 = 0; // 0-value data handling
	else vec100 = (dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].u-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].u)/2;

	xwind = dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].u +
			vec001*(tz0-(zidx+0.5)*zspan)*zbasis/(0.5*zspan) +
			vec010*(ty0-(yidx+0.5)*yspan)*ybasis/(0.5*yspan) +
			vec100*(tx0-(xidx+0.5)*xspan)*xbasis/(0.5*xspan);


	if(zidx+1*zbasis>=numz||zidx+1*zbasis<0) vec001 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].v)<1e-9) vec001 = 0; // 0-value data handling
	else vec001 = (dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].v-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].v)/2;
	
	if(yidx+1*ybasis>=numy||yidx+1*ybasis<0) vec010 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].v)<1e-9) vec010 = 0; // 0-value data handling
	else vec010 = (dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].v-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].v)/2;
	
	if(xidx+1*xbasis>=numx||xidx+1*xbasis<0) vec100 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].v)<1e-9) vec100 = 0; // 0-value data handling
	else vec100 = (dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].v-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].v)/2;

	ywind = dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].v +
			vec001*(tz0-(zidx+0.5)*zspan)*zbasis/(0.5*zspan) +
			vec010*(ty0-(yidx+0.5)*yspan)*ybasis/(0.5*yspan) +
			vec100*(tx0-(xidx+0.5)*xspan)*xbasis/(0.5*xspan);


	if(zidx+1*zbasis>=numz||zidx+1*zbasis<0) vec001 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].w)<1e-9) vec001 = 0; // 0-value data handling
	else vec001 = (dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].w-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].w)/2;
	
	if(yidx+1*ybasis>=numy||yidx+1*ybasis<0) vec010 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].w)<1e-9) vec010 = 0; // 0-value data handling
	else vec010 = (dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].w-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].w)/2;
	
	if(xidx+1*xbasis>=numx||xidx+1*xbasis<0) vec100 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].w)<1e-9) vec100 = 0; // 0-value data handling
	else vec100 = (dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].w-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].w)/2;

	zwind = dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].w +
			vec001*(tz0-(zidx+0.5)*zspan)*zbasis/(0.5*zspan) +
			vec010*(ty0-(yidx+0.5)*yspan)*ybasis/(0.5*yspan) +
			vec100*(tx0-(xidx+0.5)*xspan)*xbasis/(0.5*xspan);


	if(zidx+1*zbasis>=numz||zidx+1*zbasis<0) vec001 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].k_turb)<1e-9) vec001 = 0; // 0-value data handling
	else vec001 = (dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].k_turb-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].k_turb)/2;
	
	if(yidx+1*ybasis>=numy||yidx+1*ybasis<0) vec010 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].k_turb)<1e-9) vec010 = 0; // 0-value data handling
	else vec010 = (dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].k_turb-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].k_turb)/2;
	
	if(xidx+1*xbasis>=numx||xidx+1*xbasis<0) vec100 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].k_turb)<1e-9) vec100 = 0; // 0-value data handling
	else vec100 = (dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].k_turb-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].k_turb)/2;

	k_turb = dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].k_turb +
			vec001*(tz0-(zidx+0.5)*zspan)*zbasis/(0.5*zspan) +
			vec010*(ty0-(yidx+0.5)*yspan)*ybasis/(0.5*yspan) +
			vec100*(tx0-(xidx+0.5)*xspan)*xbasis/(0.5*xspan);


	if(zidx+1*zbasis>=numz||zidx+1*zbasis<0) vec001 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].e_turb)<1e-9) vec001 = 0; // 0-value data handling
	else vec001 = (dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx+1*zbasis)].e_turb-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].e_turb)/2;
	
	if(yidx+1*ybasis>=numy||yidx+1*ybasis<0) vec010 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].e_turb)<1e-9) vec010 = 0; // 0-value data handling
	else vec010 = (dev_cfd[(xidx)*numy*numz+(yidx+1*ybasis)*numz+(zidx)].e_turb-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].e_turb)/2;
	
	if(xidx+1*xbasis>=numx||xidx+1*xbasis<0) vec100 = 0; // Avoid Index error
	else if (abs(dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].e_turb)<1e-9) vec100 = 0; // 0-value data handling
	else vec100 = (dev_cfd[(xidx+1*xbasis)*numy*numz+(yidx)*numz+(zidx)].e_turb-dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].e_turb)/2;

	e_turb = dev_cfd[(xidx)*numy*numz+(yidx)*numz+(zidx)].e_turb +
			vec001*(tz0-(zidx+0.5)*zspan)*zbasis/(0.5*zspan) +
			vec010*(ty0-(yidx+0.5)*yspan)*ybasis/(0.5*yspan) +
			vec100*(tx0-(xidx+0.5)*xspan)*xbasis/(0.5*xspan);


	Real C0 = 1.76;

	Real Sigvel = sqrt(2*k_turb/3);

	Real Tu = 2*Sigvel*Sigvel/C0/(e_turb+1e-10);
	Real Tv = 2*Sigvel*Sigvel/C0/(e_turb+1e-10);
	Real Tw = 2*Sigvel*Sigvel/C0/(e_turb+1e-10);

	Real KH, KV;
	
	Real t_dt=tdt;

	Real Ru = exp(-t_dt/Tu);
	Real Rv = exp(-t_dt/Tv);
	Real Rw = exp(-t_dt/Tw);

	Real mu = 0.0;
	Real stdv = 1;

	int_t buffer_type=P1[i].buffer_type;
	int_t p_type_i=P1[i].p_type;

	dux_dt=Sigvel*GaussianRand(&ss, mu, stdv)*sqrt(1-Ru*Ru);			// x-directional acceleration
	duy_dt=Sigvel*GaussianRand(&ss, mu, stdv)*sqrt(1-Rv*Rv);			// y-directional acceleration
	duz_dt=Sigvel*GaussianRand(&ss, mu, stdv)*sqrt(1-Rw*Rw);			// z-directional acceleration

	uxc=tux0*Ru+dux_dt;										// correct x-directional velocity
	uyc=tuy0*Rv+duy_dt;										// correct y-directional velocity
	uzc=tuz0*Rw+duz_dt;	


	xc=tx0-(xwind+uxc)*(t_dt);												// correct x-directional position
	yc=ty0-(ywind+uyc)*(t_dt);												// correct Y-directional position
	zc=tz0-(zwind+uzc)*(t_dt);	
	//zc=tz0;											// correct Z-directional position

	P1[i].x=xc;															// update x-directional position
	P1[i].y=yc;															// update y-directional position
	P1[i].z=zc;															// update z-directional position
	P1[i].sigma=sc;

	P1[i].ux=uxc;														// update x-directional velocity
	P1[i].uy=uyc;														// update y-directional velocity
	P1[i].uz=uzc;														// update z-directional velocity

	P1[i].xwind = xwind;
	P1[i].ywind = ywind;
	P1[i].zwind = zwind;
	P1[i].k_turb = k_turb;
	P1[i].e_turb = e_turb;
	P1[i].yplus = yplus;
	P1[i].Tscale = Tu;
	P1[i].Sigvel = Sigvel;

}

__global__ void KERNEL_time_update_GV(const Real tdt, Real tt, Real tend, part1*P1, part2*P2, cfd_mesh* dev_cfd, Real xmin, Real xmax, Real xspan, Real ymin, Real ymax, Real yspan)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;

	// if(i>=k_num_part2) return;
	// if(P1[i].i_type!=inout) return;

	unsigned long long seed;
	curandState ss;

	if (P1[i].seed<1) {
		P1[i].seed=i;
		seed=i;
	}
	else{
		seed = P1[i].seed;
		seed = seed*3+36893211;
		seed = seed%73782322;
		P1[i].seed = seed;
	}

	//printf("seed=%d\n", seed);

	curand_init(seed, 1, 1, &ss);

	if(P2[i].y0>=0.5025||P2[i].y0<=0) {
		P1[i].x = 0.00;
		P1[i].y = 0.25;
		P2[i].x0 = 0.00;
		P2[i].y0 = 0.25;
		P1[i].ux=0;														
		P1[i].uy=0;
		P2[i].ux0=0;
		P2[i].uy0=0;
		P1[i].i_type=3;
	}

	if(P2[i].x0>=3.0||P2[i].x0<-0.01) {
		P1[i].x = 0.00;
		P1[i].y = 0.25;
		P2[i].x0 = 0.00;
		P2[i].y0 = 0.25;
		P1[i].ux=0;														
		P1[i].uy=0;
		P2[i].ux0=0;
		P2[i].uy0=0;
		P1[i].i_type=3;
	}

	if(P1[i].y>=0.5025||P1[i].y<=0) {
		P1[i].x = 0.00;
		P1[i].y = 0.25;
		P2[i].x0 = 0.00;
		P2[i].y0 = 0.25;
		P1[i].ux=0;														
		P1[i].uy=0;
		P2[i].ux0=0;
		P2[i].uy0=0;
		P1[i].i_type=3;
	}

	if(P1[i].x>=3.0||P1[i].x<-0.01) {
		P1[i].x = 0.00;
		P1[i].y = 0.25;
		P2[i].x0 = 0.00;
		P2[i].y0 = 0.25;
		P1[i].ux=0;														
		P1[i].uy=0;
		P2[i].ux0=0;
		P2[i].uy0=0;
		P1[i].i_type=3;
	}

	if(i>=k_num_part2) return;
	//if(P1[i].p_type==0) return;
	if(P1[i].i_type==3) return;

	Real tx0,ty0,tz0,ts0,xc,yc,zc,sc;									// position
	Real tux0,tuy0,tuz0,uxc,uyc,uzc;						// velocity
	Real tux,tuy,tuz;														// velocity
	Real dux_dt,duy_dt,duz_dt;									// accleration (time derivative of velocity)

	Real k_turb, e_turb, yplus;
	Real xwind, ywind, zwind;

	tx0=P2[i].x0;														// x-directional initial position
	ty0=P2[i].y0;														// x-directional initial position
	tz0=P2[i].z0;														// x-directional initial position
	ts0=P2[i].sigma0;
	
	tux0=P2[i].ux0;						// x-directional initial velocity
	tuy0=P2[i].uy0;						// y-directional initial velocity
	tuz0=P2[i].uz0;						// z-directional initial velocity

	// int numx = round((xmax-xmin)/xspan);
	// int numy = round((ymax-ymin)/yspan);

	// int xidx;
	// int yidx;

	// xidx = floor((tx0-xmin)/(xspan)+0.00001);
	// //if (xidx==round(xmax/xspan)) xidx = round(xmax/xspan)-1;
	// yidx = floor((ty0-ymin)/(yspan)+0.00001);
	//if (yidx==round(ymax/yspan)) yidx = round(ymax/yspan)-1;

	//printf("(%d, %d) ", xidx, yidx);
	//printf("tx0 = %f\n",tx0);
	// printf("yidx = %d\n",yidx);



	xwind = 0.3;
	//ywind = 0;
	ywind = 0.0;
	zwind = 0.0;

	// k_turb = dev_cfd[xidx*numy+yidx].k_turb;
	// e_turb = dev_cfd[xidx*numy+yidx].e_turb;
	// yplus = dev_cfd[xidx*numy+yidx].yplus;

	Real C0 = 1.0;
	Real Tu = 0.0001;
	Real Tv = 0.0001;
	Real Tw = 0.0001;

	// printf("xidx = %d, yidx = %d, xwind = %f, ywind = %f\n", xidx, yidx, xwind, ywind);
	// printf("k_turb = %f, e_turb = %f\n", k_turb, e_turb);
	// printf("Time scale = %f\n", Tu);
	
	Real KH, KV;
	
	Real t_dt=tdt;

	Real Ru = exp(-t_dt/Tu);
	Real Rv = exp(-t_dt/Tv);
	Real Rw = exp(-t_dt/Tw);

	Real mu = 0.0;
	Real stdv = 1.0;

	int_t buffer_type=P1[i].buffer_type;
	int_t p_type_i=P1[i].p_type;

	// Real Ru = 0;
	// Real Rv = 0;
	// Real Rw = 0;

	Real Sigvel = 1;
	//printf("sig = %f\n", Sigvel);

	// dux_dt=Sigvel*curand_normal(&ss)*sqrt(1-Ru*Ru);			// x-directional acceleration
	// duy_dt=Sigvel*curand_normal(&ss)*sqrt(1-Rv*Rv);			// y-directional acceleration
	// duz_dt=Sigvel*curand_normal(&ss)*sqrt(1-Rw*Rw);			// z-directional acceleration

	dux_dt=Sigvel*GaussianRand(&ss, mu, stdv)*sqrt(1-Ru*Ru);			// x-directional acceleration
	duy_dt=Sigvel*GaussianRand(&ss, mu, stdv)*sqrt(1-Rv*Rv);			// y-directional acceleration
	duz_dt=Sigvel*GaussianRand(&ss, mu, stdv)*sqrt(1-Rw*Rw);			// z-directional acceleration

	//if(i==10) printf("%f\n",duy_dt);

	uxc=tux0*Ru+dux_dt;										// correct x-directional velocity
	uyc=tuy0*Rv+duy_dt;										// correct y-directional velocity
	uzc=tuz0*Rw+duz_dt;	


	// dux_dt=-tux0*t_dt/Tu+0.005*GaussianRand(&ss, mu, stdv)*sqrt(2*t_dt/Tu);			// x-directional acceleration
	// duy_dt=-tuy0*t_dt/Tv+0.005*GaussianRand(&ss, mu, stdv)*sqrt(2*t_dt/Tv);			// y-directional acceleration
	// duz_dt=-tuz0*t_dt/Tw+0.005*GaussianRand(&ss, mu, stdv)*sqrt(2*t_dt/Tw);			// z-directional acceleration


	// uxc=tux0+dux_dt;										// correct x-directional velocity
	// uyc=tuy0+duy_dt;										// correct y-directional velocity
	// uzc=tuz0+duz_dt;	


	xc=tx0+(xwind+uxc)*(t_dt);												// correct x-directional position
	yc=ty0+(ywind+uyc)*(t_dt);												// correct Y-directional position
	zc=tz0+(zwind+uzc)*(t_dt)*(p_type_i>0);	
	//zc=tz0;											// correct Z-directional position

	P1[i].x=xc;															// update x-directional position
	P1[i].y=yc;															// update y-directional position
	P1[i].z=zc;															// update z-directional position
	P1[i].sigma=sc;

	P1[i].ux=uxc;														// update x-directional velocity
	P1[i].uy=uyc;														// update y-directional velocity
	P1[i].uz=uzc;														// update z-directional velocity

	P1[i].xwind = xwind;
	P1[i].ywind = ywind;
	P1[i].k_turb = k_turb;
	P1[i].e_turb = e_turb;
	P1[i].yplus = yplus;
	P1[i].Tscale = Tu;
	P1[i].Sigvel = Sigvel;
	

}

__global__ void KERNEL_clc_predictor_Dispersion_GV(Real tdt,Real ttime,part1*P1,part2*P2,part3*P3)
{
	int_t i=threadIdx.x+blockIdx.x*blockDim.x;

	if(i>=k_num_part2) return;
	//if(P1[i].p_type==0) return;
	if(P1[i].i_type==3) return;

	unsigned int seed;
	curandState ss;
	curand_init(seed, 0, 0, &ss);

	int_t p_typei;
	Real tx0,ty0,tz0,ts0,txp,typ,tzp,tsp;
	Real tux0,tuy0,tuz0,tuxp,tuyp,tuzp;
	Real tdux_dt0,tduy_dt0,tduz_dt0;
	Real t_dt;
	Real uyt;

	int_t buffer_type=P1[i].buffer_type;

	t_dt=tdt;
	p_typei=P1[i].p_type;

	if(P1[i].y>=0.5025||P1[i].y<=0) {
		P1[i].x = 0.00;
		P1[i].y = 0.25;
		P2[i].x0 = 0.00;
		P2[i].y0 = 0.25;
		P1[i].ux=0;														
		P1[i].uy=0;
		P2[i].ux0=0;
		P2[i].uy0=0;
		P1[i].i_type=3;

	}

	if(P2[i].y0>=0.5025||P2[i].y0<=0) {
		P1[i].x = 0.00;
		P1[i].y = 0.25;
		P2[i].x0 = 0.00;
		P2[i].y0 = 0.25;
		P1[i].ux=0;														
		P1[i].uy=0;
		P2[i].ux0=0;
		P2[i].uy0=0;
		P1[i].i_type=3;

	}

	if(P1[i].x>=3.0||P1[i].x<-0.01) {
		P1[i].x = 0.00;
		P1[i].y = 0.25;
		P2[i].x0 = 0.00;
		P2[i].y0 = 0.25;
		P1[i].ux=0;														
		P1[i].uy=0;
		P2[i].ux0=0;
		P2[i].uy0=0;
		P1[i].i_type=3;

	}

	if(p_typei==MOVING){
		P2[i].x0=P1[i].x;
		P2[i].y0=P1[i].y;
		P2[i].z0=P1[i].z;
		P2[i].sigma0=P1[i].sigma;

		P1[i].ux=0.0;
		P1[i].uy=0.0;
		P1[i].uz=0.0;
		P2[i].ux0=0.0;
		P2[i].uy0=0.0;
		P2[i].uz0=0.0;

	}else{
		tx0=P1[i].x;															// initial x-directional position
		ty0=P1[i].y;															// initial y-directional position
		tz0=P1[i].z;
		ts0=P1[i].sigma;															// initial z-directional position
		if(p_typei>0){

			tux0=P1[i].ux;													// initial x-directional velocity
			tuy0=P1[i].uy;													// initial y-directional velocity
			tuz0=P1[i].uz;													// initial z-directional velocity

		}else{
			txp=tx0;typ=ty0;tzp=tz0;tsp=ts0;
			tuxp=P1[i].ux;
			tuyp=P1[i].uy;
			tuzp=P1[i].uz;
		}

		P1[i].x=txp;															// Update particle data by predicted x-directional position
		P1[i].y=typ;															// Update particle data by predicted y-directional position
		P1[i].z=tzp;															// Update particle data by predicted z-directional position
		P1[i].sigma=tsp;
		P1[i].ux=tuxp;														// Update particle data by predicted x-directional velocity
		P1[i].uy=tuyp;														// Update particle data by predicted y-directional velocity
		P1[i].uz=tuzp;														// Update particle data by predicted z-directional velocity

		P2[i].x0=tx0;															// update x-directional position
		P2[i].y0=ty0;															// update y-directional position
		P2[i].z0=tz0;															// update z-directional position
		P2[i].sigma0=ts0;
		P2[i].ux0=tux0;														// update x-directional velocity
		P2[i].uy0=tuy0;														// update y-directional velocity
		P2[i].uz0=tuz0;														// update z-directional velocity
	}

}

__global__ void KERNEL_clc_predictor_Dispersion(Real tdt,Real ttime,part1*P1,part2*P2,part3*P3)
{
	int_t i=threadIdx.x+blockIdx.x*blockDim.x;


	if(i>=k_num_part2) return;
	//if(P1[i].p_type==0) return;
	if(P1[i].i_type==3) return;

	int_t p_typei;
	double tmp;

	int_t buffer_type=P1[i].buffer_type;

	p_typei=P1[i].p_type;

	P2[i].x0=P1[i].x;															// update x-directional position
	P2[i].y0=P1[i].y;															// update y-directional position
	P2[i].z0=P1[i].z;															// update z-directional position
	
	P2[i].ux0=P1[i].ux;														// update x-directional velocity
	P2[i].uy0=P1[i].uy;														// update y-directional velocity
	P2[i].uz0=P1[i].uz;														// update z-directional velocity

}

__global__ void KERNEL_boundary_particle_handling_1(const Real tdt, Real tt, Real tend, part1*P1, part2*P2)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;

	if(i>=k_num_part2) return;
	if(P1[i].i_type==3) return;

	double tmp;

	if(P2[i].y0>=(0.5-BUF)*SIZ&&P2[i].uy0>0) {
		tmp = P2[i].uy0;
		P2[i].uy0 = -tmp;
	}

	if(P2[i].y0<=BUF*SIZ&&P2[i].uy0<0) {
		tmp = P2[i].uy0;
		P2[i].uy0 = -tmp;
	}

	if(P2[i].y0>=0.5025*SIZ||P2[i].y0<=0) {
		P2[i].x0 = 0.00;
		P2[i].y0 = 0.00;
		P2[i].ux0=0;
		P2[i].uy0=0;
		P1[i].i_type=3;
	}

	if(P2[i].x0>=(3.0-BUF)*SIZ||P2[i].x0<-0.00001*SIZ) {
		P2[i].x0 = 0.00;
		P2[i].y0 = 0;
		P2[i].ux0=0;
		P2[i].uy0=0;
		P1[i].i_type=3;
	}

	if(OBSTACLE){

		if(P2[i].x0>=(1.6-BUF)*SIZ&&P2[i].x0<=(1.6+BUF)*SIZ&&P2[i].y0<=0.325*SIZ&&P2[i].y0>=0.175*SIZ&&P2[i].ux0>0){
			tmp = P2[i].ux0;
			P2[i].ux0 = -tmp;
		}

		if(P2[i].x0>=(1.67-BUF)*SIZ&&P2[i].x0<=(1.67+BUF)*SIZ&&P2[i].y0<=0.325*SIZ&&P2[i].y0>=0.175*SIZ&&P2[i].ux0<0){
			tmp = P2[i].ux0;
			P2[i].ux0 = -tmp;
		}
	
		if(P2[i].x0>=1.6*SIZ&&P2[i].x0<=1.67*SIZ&&P2[i].y0<=(0.325+BUF)*SIZ&&P2[i].y0>=(0.325-BUF)*SIZ&&P2[i].uy0<0){
			tmp = P2[i].uy0;
			P2[i].uy0 = -tmp;
		}

		if(P2[i].x0>=1.6*SIZ&&P2[i].x0<=1.67*SIZ&&P2[i].y0<=(0.175+BUF)*SIZ&&P2[i].y0>=(0.175-BUF)*SIZ&&P2[i].uy0>0){
			tmp = P2[i].uy0;
			P2[i].uy0 = -tmp;
		}
	
		if(P2[i].x0>=1.0*SIZ&&P2[i].x0<=1.07*SIZ&&P2[i].y0<=0.07*SIZ) {
			P2[i].x0 = 0.00;
			P2[i].y0 = 0;
			P2[i].ux0=0;
			P2[i].uy0=0;
			P1[i].i_type=3;
		}
	
		if(P2[i].x0>=1.6*SIZ&&P2[i].x0<=1.67*SIZ&&P2[i].y0<=0.325*SIZ&&P2[i].y0>=0.175*SIZ) {
			P2[i].x0 = 0.00;
			P2[i].y0 = 0;
			P2[i].ux0=0;
			P2[i].uy0=0;
			P1[i].i_type=3;
		}
	}

}

__global__ void KERNEL_boundary_particle_handling_2(const Real tdt, Real tt, Real tend, part1*P1, part2*P2)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;

	if(i>=k_num_part2) return;
	if(P1[i].i_type==3) return;

	double tmp;

	if(P2[i].y0>=(0.5-BUF)*SIZ&&P2[i].uy0>0) {
		tmp = P2[i].uy0;
		P2[i].uy0 = -tmp;
	}

	if(P2[i].y0<=BUF*SIZ&&P2[i].uy0<0) {
		tmp = P2[i].uy0;
		P2[i].uy0 = -tmp;
	}

	if(P2[i].y0>=0.5025*SIZ||P2[i].y0<=0) {
		P2[i].x0 = 0.00;
		P2[i].y0 = 0.00;
		P2[i].ux0=0;
		P2[i].uy0=0;
		P1[i].i_type=3;
	}

	if(P2[i].x0>=(3.0-BUF)*SIZ||P2[i].x0<-0.00001*SIZ) {
		P2[i].x0 = 0.00;
		P2[i].y0 = 0;
		P2[i].ux0=0;
		P2[i].uy0=0;
		P1[i].i_type=3;
	}

	if(OBSTACLE){

	
		if(P2[i].x0>=0.8*SIZ&&P2[i].x0<=0.87*SIZ&&P2[i].y0<=0.07*SIZ) {
			P2[i].x0 = 0.00;
			P2[i].y0 = 0;
			P2[i].ux0=0;
			P2[i].uy0=0;
			P1[i].i_type=3;
		}

		if(P2[i].x0>=1.5*SIZ&&P2[i].x0<=1.57*SIZ&&P2[i].y0>=0.43*SIZ) {
			P2[i].x0 = 0.00;
			P2[i].y0 = 0;
			P2[i].ux0=0;
			P2[i].uy0=0;
			P1[i].i_type=3;
		}

	}

}


__global__ void particle_releasing_Dispersion(Real tdt,Real ttime,Real tend,part1*P1) {

	int_t j;
	double ttend;
	ttend = tend;
	if (ttime<=ttend){
		for(j=k_num_part2*(ttime)/(ttend); j<k_num_part2*(ttime+tdt)/(ttend); j++){
			P1[j].i_type=1;
		}
	}
	
}

void particle_releasing_CFD(Real tdt,Real ttime,Real tend,part1*P1) {

	int_t part_num_per_dt;

	part_num_per_dt = floor(num_part2*tdt/tend);
	// printf("part_num_per_dt=%d\n", part_num_per_dt);
	// printf("num_part2=%d\n", num_part2);
	// printf("tdt/tend=%f\n", tdt/tend);
	// printf("part_num_per_dt=%d\n", part_num_per_dt);

	printf("P1[%d].x=%f\n", 1, P1[1].x);

	for(int i=0; i<part_num_per_dt; i++){
		printf("P1[%d].i_type1=%d\n", i, P1[i].i_type);
		P1[i].i_type=1;
		printf("P1[%d].i_type=%d\n", i, P1[i].i_type);
	}

	// while(1){
	// 	//printf("particle_counter=%d\n", particle_counter);
	// 	for(int i=0; i<k_num_part2; i++){
	// 		printf("particle_counter=%d\n", particle_counter);
	// 		//printf("P1[i].i_type=%d\n", P1[i].i_type);
	// 		if(P1[i].i_type>1){
	// 			P1[i].i_type=1;
	// 			particle_counter++;
	// 			//printf("P1[i].i_type=%d\n", P1[i].i_type);
	// 		}
	// 		else continue;
	// 		if(particle_counter>=part_num_per_dt) break;
	// 	}
	// 	if(particle_counter>=part_num_per_dt) break;
	// }

}

__global__ void KERNEL_boundary_particle_handling_3D2(const Real tdt, Real tt, Real tend, part1*P1, part2*P2)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;

	if(i>=k_num_part2) return;
	if(P1[i].i_type==3) return;

	double tmp;


	if(P2[i].y0>=10.0||P2[i].y0<=0) {
		//P2[i].x0 = 0.00;
		//P2[i].y0 = 0.00;
		P2[i].ux0=0;
		P2[i].uy0=0;
		P1[i].i_type=3;
	}

	if(P2[i].x0>=10.0||P2[i].x0<=0) {
		//P2[i].x0 = 0.00;
		//P2[i].y0 = 0;
		P2[i].ux0=0;
		P2[i].uy0=0;
		P1[i].i_type=3;
	}

	if(P2[i].z0>=5.0||P2[i].z0<=0) {
		//P2[i].x0 = 0.00;
		//P2[i].y0 = 0;
		P2[i].ux0=0;
		P2[i].uy0=0;
		P1[i].i_type=3;
	}

}

__global__ void KERNEL_boundary_particle_handling_3D1(const Real tdt, Real tt, Real tend, part1*P1, part2*P2, Real xmin, Real xmax, Real xspan, Real ymin, Real ymax, Real yspan, Real zmin, Real zmax, Real zspan)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;

	if(i>=k_num_part2) return;
	if(P1[i].i_type==3) return;

	double tmp;


	if(P2[i].y0>=ymax-yspan||P2[i].y0<=ymin) { // 19
		//P2[i].x0 = 0.00;
		//P2[i].y0 = 0.00;
		P2[i].ux0=0;
		P2[i].uy0=0;
		P1[i].i_type=3;
	}

	if(P2[i].x0>=xmax-xspan||P2[i].x0<=xmin) { // 33
		//P2[i].x0 = 0.00;
		//P2[i].y0 = 0;
		P2[i].ux0=0;
		P2[i].uy0=0;
		P1[i].i_type=3;
	}

	if(P2[i].z0>=zmax-zspan||P2[i].z0<=zmin) { // 52
		//P2[i].x0 = 0.00;
		//P2[i].y0 = 0;
		P2[i].ux0=0;
		P2[i].uy0=0;
		P1[i].i_type=3;
	}

}