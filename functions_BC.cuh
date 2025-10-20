////////////////////////////////////////////////////////////////////////
#define margin	-0.0 // penetartion box margin
////////////////////////////////////////////////////////////////////////

__host__ __device__ void penetration_box_2D(Real*xi_, Real*yi_, Real*uxi_, Real*uyi_)
{
	Real F_box;
	Real x_b_max,x_b_min,y_b_max,y_b_min;
	Real xi=*xi_;
	Real yi=*yi_;
	Real uxi=*uxi_;
	Real uyi=*uyi_;

	x_b_max=k_x_max+margin;
	x_b_min=k_x_min-margin;
	y_b_max=k_y_max+margin;
	y_b_min=k_y_min-margin;

	F_box=fmax(((xi-x_b_max)*(xi-x_b_min)),((yi-y_b_max)*(yi-y_b_min)));
	if(F_box<=0) return;

	Real cpx,cpy;
	Real sgn_x,sgn_y,sgn_m;
	Real nx_box,ny_box;

	//contact point
	cpx=fmin(x_b_max,fmax(x_b_min,xi));
	cpy=fmin(y_b_max,fmax(y_b_min,yi));
	sgn_x=(cpx-xi)/(abs(cpx-xi)+1e-10);
	sgn_y=(cpy-yi)/(abs(cpy-yi)+1e-10);
	sgn_m=sqrtf(sgn_x*sgn_x+sgn_y*sgn_y);
	nx_box=sgn_x/(sgn_m+1e-10);
	ny_box=sgn_y/(sgn_m+1e-10);

	*xi_=cpx;
	*yi_=cpy;
	*uxi_=uxi-2*(uxi*nx_box+uyi*ny_box)*nx_box;
	*uyi_=uyi-2*(uxi*nx_box+uyi*ny_box)*ny_box;
}

__host__ __device__ void penetration_box_3D(Real* xi_, Real* yi_, Real* zi_, Real* uxi_, Real* uyi_, Real* uzi_)
{
	Real F_box;
	Real x_b_max,x_b_min,y_b_max,y_b_min,z_b_max,z_b_min;

	Real xi=*xi_;
	Real yi=*yi_;
	Real zi=*zi_;
	Real uxi=*uxi_;
	Real uyi=*uyi_;
	Real uzi=*uzi_;

	x_b_max=k_x_max+margin;
	x_b_min=k_x_min-margin;
	y_b_max=k_y_max+margin;
	y_b_min=k_y_min-margin;
	z_b_max=k_z_max+margin;
	z_b_min=k_z_min-margin;


	F_box=fmax(fmax(((xi-x_b_max)*(xi-x_b_min)),((yi-y_b_max)*(yi-y_b_min))),((zi-z_b_max)*(zi-z_b_min)));
	if(F_box<=0) return;

	Real cpx,cpy,cpz;
	Real sgn_x,sgn_y,sgn_z,sgn_m;
	Real nx_box,ny_box,nz_box;
	//contact point
	cpx=fmin(x_b_max,fmax(x_b_min,xi));
	cpy=fmin(y_b_max,fmax(y_b_min,yi));
	cpz=fmin(z_b_max,fmax(z_b_min,zi));
	sgn_x=(cpx-xi)/(abs(cpx-xi)+1e-10);
	sgn_y=(cpy-yi)/(abs(cpy-yi)+1e-10);
	sgn_z=(cpz-zi)/(abs(cpy-zi)+1e-10);
	sgn_m=sqrtf(sgn_x*sgn_x+sgn_y*sgn_y+sgn_z*sgn_z);
	nx_box=sgn_x/(sgn_m+1e-10);
	ny_box=sgn_y/(sgn_m+1e-10);
	nz_box=sgn_z/(sgn_m+1e-10);

	*xi_=cpx;
	*yi_=cpy;
	*zi_=cpz;
	*uxi_=uxi-2*(uxi*nx_box+uyi*ny_box+uzi*nz_box)*nx_box;
	*uyi_=uyi-2*(uxi*nx_box+uyi*ny_box+uzi*nz_box)*ny_box;
	*uzi_=uzi-2*(uxi*nx_box+uyi*ny_box+uzi*nz_box)*nz_box;
}


__global__ void KERNEL_boundary2D(int_t*g_str,int_t*g_end,part1*P1)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type>i_type_crt) return;

	int_t icell,jcell;
	uint_t p_type_i;
	p_type_i=P1[i].p_type;
	if(p_type_i>0) return;

	Real xi,yi,uxi,uyi;
	Real search_range,tmp_h,tmp_A;
	Real tmpx,tmpy,flt;

	tmp_h=P1[i].h;
	tmp_A=calc_tmpA(tmp_h);
	search_range=k_search_kappa*tmp_h;	// search range

	xi=P1[i].x;
	yi=P1[i].y;
	uxi=P1[i].ux;
	uyi=P1[i].uy;

	// calculate I,J,K in cell
	if((k_x_max==k_x_min)){icell=0;}
	else{icell=min(floor((xi-k_x_min)/(k_x_max-k_x_min)*k_NI),k_NI-1);}
	if((k_y_max==k_y_min)){jcell=0;}
	else{jcell=min(floor((yi-k_y_min)/(k_y_max-k_y_min)*k_NJ),k_NJ-1);}
	// out-of-range handling
	if(icell<0) icell=0;	if(jcell<0) jcell=0;

	tmpx=0.0;
	tmpy=0.0;
	flt=1.0e-10;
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

					tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj))+1e-20;
					if(tdist<search_range){
						uint_t p_type_j;
						Real twij,uxj,uyj;
						twij=calc_kernel_wij(tmp_A,tmp_h,tdist);
						p_type_j=P1[j].p_type;
						uxj=P1[j].ux;
						uyj=P1[j].uy;

						// noslip boundary condition
						if(k_noslip_bc==1){
							if(p_type_j>0){
								tmpx+=uxj*twij;
								tmpy+=uyj*twij;
								flt+=twij;
							}
						}

					}
				}
			}
		}
	}

	// noslip boundary condition
	if(k_noslip_bc==1){

		if ((p_type_i == BOUNDARY) || (p_type_i==MOVING)){
			P1[i].ux=2*uxi*(p_type_i==MOVING)-tmpx/flt;
			P1[i].uy=2*uyi*(p_type_i==MOVING)-tmpy/flt;
		}

	}


	// penetration box
	if(k_penetration_solve==1) {
		penetration_box_2D(&xi, &yi, &uxi, &uyi);
		P1[i].x=xi;
		P1[i].y=yi;
		P1[i].ux=uxi;
		P1[i].uy=uyi;
	}
}

////////////////////////////////////////////////////////////////////////
__global__ void KERNEL_boundary3D(int_t*g_str,int_t*g_end,part1*P1)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type>i_type_crt) return;

	int_t icell,jcell,kcell;
	uint_t p_type_i;
	p_type_i=P1[i].p_type;
	if(p_type_i>0) return;

	Real xi,yi,zi,uxi,uyi,uzi;
	Real search_range,tmp_h,tmp_A;
	Real tmpx,tmpy,tmpz,flt;

	tmp_h=P1[i].h;
	tmp_A=calc_tmpA(tmp_h);
	search_range=k_search_kappa*tmp_h;	// search range

	xi=P1[i].x;
	yi=P1[i].y;
	zi=P1[i].z;
	uxi=P1[i].ux;
	uyi=P1[i].uy;
	uzi=P1[i].uz;

	// calculate I,J,K in cell
	if((k_x_max==k_x_min)){icell=0;}
	else{icell=min(floor((xi-k_x_min)/(k_x_max-k_x_min)*k_NI),k_NI-1);}
	if((k_y_max==k_y_min)){jcell=0;}
	else{jcell=min(floor((yi-k_y_min)/(k_y_max-k_y_min)*k_NJ),k_NJ-1);}
	if((k_z_max==k_z_min)){kcell=0;}
	else{kcell=min(floor((zi-k_z_min)/(k_z_max-k_z_min)*k_NK),k_NK-1);}
	// out-of-range handling
	if(icell<0) icell=0;	if(jcell<0) jcell=0;	if(kcell<0) kcell=0;

	tmpx=0.0;
	tmpy=0.0;
	tmpz=0.0;
	flt=1.0e-10;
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

						tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj)+(zi-zj)*(zi-zj))+1e-20;
						if(tdist<search_range){
							uint_t p_type_j;
							Real twij,uxj,uyj,uzj;
							twij=calc_kernel_wij(tmp_A,tmp_h,tdist);
							p_type_j=P1[j].p_type;
							uxj=P1[j].ux;
							uyj=P1[j].uy;
							uzj=P1[j].uz;

							// noslip boundary condition
							if(k_noslip_bc==1){
								if(p_type_j>0){
									tmpx+=uxj*twij;
									tmpy+=uyj*twij;
									tmpz+=uzj*twij;
									flt+=twij;
								}
							}


						}
					}
				}
			}
		}
	}

	// noslip boundary condition
	if(k_noslip_bc==1){
		if ((p_type_i == BOUNDARY) || (p_type_i==MOVING)){
			P1[i].ux=2*uxi*(p_type_i==MOVING)-tmpx/flt;
			P1[i].uy=2*uyi*(p_type_i==MOVING)-tmpy/flt;
			P1[i].uz=2*uzi*(p_type_i==MOVING)-tmpz/flt;

		}
	}



	// penetration box
	if(k_penetration_solve==1) {
		penetration_box_3D(&xi, &yi, &zi, &uxi, &uyi, &uzi);
		P1[i].x=xi;
		P1[i].y=yi;
		P1[i].z=zi;
		P1[i].ux=uxi;
		P1[i].uy=uyi;
		P1[i].uz=uzi;
	}
}
////////////////////////////////////////////////////////////////////////
__global__ void KERNEL_periodic2D(int_t*g_str,int_t*g_end,part1*P1,part1*TP1,part2*P2)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(TP1[i].buffer_type<=0 || TP1[i].buffer_type>2) return;

	int_t icell,jcell;
	Real xi,yi;
	Real rho_ref_i;
	Real search_range,tmp_h,tmp_A,tmp_R,tmp_Rx,tmp_Ry;
	Real tsizing=0.3;

	tmp_h=TP1[i].h;
	tmp_A=calc_tmpA(tsizing*tmp_h);
	search_range=k_search_kappa*tmp_h;	// search range
 	
	 // (CAUTION)
	xi=TP1[i].x;
	if (TP1[i].buffer_type==Inlet) yi=(L3-3.5*tmp_h/h_coeff+L1);
	if (TP1[i].buffer_type==Outlet) yi=(L2+3.5*tmp_h/h_coeff+L1);

	rho_ref_i=P2[i].rho_ref;

	// calculate I,J,K in cell
	if((k_x_max==k_x_min)){icell=0;}
	else{icell=min(floor((xi-k_x_min)/(k_x_max-k_x_min)*k_NI),k_NI-1);}
	if((k_y_max==k_y_min)){jcell=0;}
	else{jcell=min(floor((yi-k_y_min)/(k_y_max-k_y_min)*k_NJ),k_NJ-1);}
	// out-of-range handling
	if(icell<0) icell=0;	if(jcell<0) jcell=0;

	tmp_R=0.0;	tmp_Rx=0.0;	tmp_Ry=0.0;
	for(int_t y=-1;y<=1;y++){
		for(int_t x=-1;x<=1;x++){
			// int_t k=(icell+x)+k_NI*(jcell+y);
			int_t k=idx_cell(icell+x,jcell+y,0);
			if(((icell+x)<0)||((icell+x)>(k_NI-1))||((jcell+y)<0)||((jcell+y)>(k_NJ-1))) continue;
			if(g_str[k]!=cu_memset){
				int_t fend=g_end[k];
				for(int_t j=g_str[k];j<fend;j++){
					Real xj,yj,tdist,uxj,uyj,rhoj;
					int_t p_type_j, buffer_type_j;

					p_type_j=TP1[j].p_type;
					buffer_type_j=TP1[j].buffer_type;
					xj=TP1[j].x;
					yj=TP1[j].y;

					rhoj=TP1[j].rho;
					uxj=TP1[j].ux;
					uyj=TP1[j].uy;
					

					tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj));
					if(tdist<search_range*tsizing){
						Real twij,mj,rho_ref_j;
						twij=calc_kernel_wij(tmp_A,tmp_h*tsizing,tdist);
						mj=TP1[j].m;
						rho_ref_j=P2[j].rho_ref;

						tmp_Rx+=(mj/rho_ref_j)*uxj*twij*((buffer_type_j==0)&&(p_type_j>0)&&(p_type_j!=MOVING));		// 생성 입자 x방향 속도성분
						tmp_Ry+=(mj/rho_ref_j)*uyj*twij*((buffer_type_j==0)&&(p_type_j>0)&&(p_type_j!=MOVING));		// 생성 입자 y방향 속도성분
						tmp_R+=(mj/rhoj)*twij*((buffer_type_j==0)&&(p_type_j>0)&&(p_type_j!=MOVING));							// 필터
					}
				}
			}
		}
	}
	//TP1[i].ux=tmp_Rx/tmp_R;
	TP1[i].ux=0.0;
	TP1[i].uy=tmp_Ry/tmp_R;
	
	//if (TP1[i].buffer_type==Inlet) TP1[i].ux=0.0;
	
}
////////////////////////////////////////////////////////////////////////
__global__ void KERNEL_periodic3D(int_t*g_str,int_t*g_end,part1*P1,part1*TP1,part2*P2)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(TP1[i].buffer_type<=0) return;

	int_t icell,jcell,kcell;
	Real xi,yi,zi;
	Real rho_ref_i;
	Real search_range,tmp_h,tmp_A,tmp_Rx,tmp_Ry,tmp_Rz,tmp_R;

	tmp_h=TP1[i].h;
	tmp_A=calc_tmpA(tmp_h);
	search_range=k_search_kappa*tmp_h;	// search range

	xi=TP1[i].x;
	yi=(L3-5.5*tmp_h/h_coeff+L1);
	zi=TP1[i].z;						// (CAUTION)
	rho_ref_i=P2[i].rho_ref;

	// calculate I,J,K in cell
	if((k_x_max==k_x_min)){icell=0;}
	else{icell=min(floor((xi-k_x_min)/(k_x_max-k_x_min)*k_NI),k_NI-1);}
	if((k_y_max==k_y_min)){jcell=0;}
	else{jcell=min(floor((yi-k_y_min)/(k_y_max-k_y_min)*k_NJ),k_NJ-1);}
	if((k_z_max==k_z_min)){kcell=0;}
	else{kcell=min(floor((zi-k_z_min)/(k_z_max-k_z_min)*k_NK),k_NK-1);}
	// out-of-range handling
	if(icell<0) icell=0;	if(jcell<0) jcell=0;	if(kcell<0) kcell=0;

	tmp_Rx=0.0;	tmp_Ry=0.0; tmp_Rz=0.0; tmp_R=0.0;
	for(int_t z=-1;z<=1;z++){
		for(int_t y=-1;y<=1;y++){
			for(int_t x=-1;x<=1;x++){
				// int_t k=(icell+x)+k_NI*(jcell+y)+k_NI*k_NJ*(kcell+z);
				int_t k=idx_cell(icell+x,jcell+y,kcell+z);

				if(k<0||k>=k_num_cells-1) continue;
				if(g_str[k]!=cu_memset){
					int_t fend=g_end[k];
					for(int_t j=g_str[k];j<fend;j++){
						Real xj,yj,zj,tdist;
						Real rhoj,uxj,uyj,uzj,flt_sj;
						int p_type_j, buffer_type_j;

						p_type_j=TP1[j].p_type;
						buffer_type_j=TP1[j].buffer_type;

						xj=TP1[j].x;
						yj=TP1[j].y;
						zj=TP1[j].z;

						rhoj=TP1[j].rho;
						uxj=TP1[j].ux;
						uyj=TP1[j].uy;
						uzj=TP1[j].uz;

						tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj)+(zi-zj)*(zi-zj));

						if(tdist<search_range){
							Real twij,mj,rho_ref_j;
							twij=calc_kernel_wij(tmp_A,tmp_h,tdist);
							mj=TP1[j].m;
							rho_ref_j=P2[j].rho_ref;
							tmp_Rx+=(mj/rho_ref_j)*uxj*twij*((buffer_type_j==0)&&(p_type_j>0)&&(p_type_j!=MOVING));		// 생성 입자 x방향 속도성분
							tmp_Ry+=(mj/rho_ref_j)*uyj*twij*((buffer_type_j==0)&&(p_type_j>0)&&(p_type_j!=MOVING));		// 생성 입자 y방향 속도성분
							tmp_Rz+=(mj/rho_ref_j)*uzj*twij*((buffer_type_j==0)&&(p_type_j>0)&&(p_type_j!=MOVING));		// 생성 입자 z방향 속도성분
							tmp_R+=(mj/rhoj)*twij*((buffer_type_j==0)&&(p_type_j>0)&&(p_type_j!=MOVING));							// 필터
						}
					}
				}
			}
		}
	}
	TP1[i].ux=tmp_Rx/tmp_R;
	TP1[i].uy=tmp_Ry/tmp_R;
	TP1[i].uz=tmp_Rz/tmp_R;
}
////////////////////////////////////////////////////////////////////////
__global__ void KERNEL_open_boundary_extrapolation2D(int_t*g_str,int_t*g_end,part1*P1,part3*P3,int_t tcount)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].buffer_type<=0) return;

	int_t icell,jcell;
	Real xi, xgnode_i, yi,ygnode_i;
	Real rho_ref_i;
	Real search_range, tmp_h, tmp_A, trho, tdrho_x, tdrho_y, tux, tdux_x, tdux_y, tuy, tduy_x, tduy_y;
	Real drho_x, drho_y; 
	Real dux_x, dux_y, duy_x, duy_y;
	Real tflt_s;
	Real tpres, tdpres_x, tdpres_y, dpres_x, dpres_y;
	tmp_h=P1[i].h;
	tmp_A=calc_tmpA(tmp_h);
	search_range=k_search_kappa*tmp_h;	// search range

	xi=P1[i].x;
	yi=P1[i].y;				
	
	// calculate ghost node  
	
	if(P1[i].buffer_type==Inlet){
		xgnode_i=xi;
		ygnode_i=L2+MIRROR_LENGTH*tmp_h/h_coeff;
		//ygnode_i=L2;
	}else if(P1[i].buffer_type==Outlet){
		xgnode_i=xi;
		ygnode_i=L3-MIRROR_LENGTH*tmp_h/h_coeff;
		//ygnode_i=2*L3-yi;
	}else if(P1[i].buffer_type==Left){
		xgnode_i=L_left+MIRROR_LENGTH*tmp_h/h_coeff;
		//xgnode_i=2*L_left-xi;
		ygnode_i=yi;
		//ygnode_i=L3;
	}else if(P1[i].buffer_type==Right){
		xgnode_i=L_right-MIRROR_LENGTH*tmp_h/h_coeff;
		//xgnode_i=2*L_right-xi;
		ygnode_i=yi;
		//ygnode_i=L3;
	}

	trho=tdrho_x=tdrho_y=tux=tdux_x=tdux_y=tuy=tduy_x=tduy_y=tflt_s=tpres=tdpres_x=tdpres_y=0.0;

	// calculate I,J,K in cell
	if((k_x_max==k_x_min)){icell=0;}
	else{icell=min(floor((xgnode_i-k_x_min)/(k_x_max-k_x_min)*k_NI),k_NI-1);}
	if((k_y_max==k_y_min)){jcell=0;}
	else{jcell=min(floor((ygnode_i-k_y_min)/(k_y_max-k_y_min)*k_NJ),k_NJ-1);}
	// out-of-range handling
	if(icell<0) icell=0;	if(jcell<0) jcell=0;

	for(int_t y=-1;y<=1;y++){
		for(int_t x=-1;x<=1;x++){
			// int_t k=(icell+x)+k_NI*(jcell+y);
			int_t k=idx_cell(icell+x,jcell+y,0);
			if(((icell+x)<0)||((icell+x)>(k_NI-1))||((jcell+y)<0)||((jcell+y)>(k_NJ-1))) continue;
			if(g_str[k]!=cu_memset){
				int_t fend=g_end[k];
				for(int_t j=g_str[k];j<fend;j++){
					Real xj,yj,tdist,uxj,uyj,mj,rhoj,presj;
		
					xj=P1[j].x;
					yj=P1[j].y;
					mj=P1[j].m;
					rhoj=P1[j].rho;
					uxj=P1[j].ux;
					uyj=P1[j].uy;
					presj=P1[j].pres;

					tdist=sqrt((xgnode_i-xj)*(xgnode_i-xj)+(ygnode_i-yj)*(ygnode_i-yj))+1e-20;
					if(tdist<search_range){
						Real twij, tdwij, tdwx, tdwy;
						int_t ptype_j=P1[j].p_type;
						int_t buffer_type_j=P1[j].buffer_type;
						twij=calc_kernel_wij(tmp_A,tmp_h,tdist);
						tdwij=calc_kernel_dwij(tmp_A,tmp_h,tdist);
						tdwx=(xgnode_i-xj)/tdist * tdwij;
						tdwy=(ygnode_i-yj)/tdist * tdwij;

						// tbc1+=twij*mj/rhoj*(ptype_j==0);
						// tbc2+=tdwx*mj/rhoj*(ptype_j==0);
						// tbc3+=tdwy*mj/rhoj*(ptype_j==0);

						tux+=uxj*twij*mj/rhoj*(ptype_j==1); 
						tdux_x+=uxj*tdwx*mj/rhoj*(ptype_j==1);
						tdux_y+=uxj*tdwy*mj/rhoj*(ptype_j==1);

						tuy+=uyj*twij*mj/rhoj*(ptype_j==1);
						tduy_x+=uyj*tdwx*mj/rhoj*(ptype_j==1);
						tduy_y+=uyj*tdwy*mj/rhoj*(ptype_j==1);

						trho+=rhoj*twij*mj/rhoj*(ptype_j==1);
						tdrho_x+=rhoj*tdwx*mj/rhoj*(ptype_j==1);
						tdrho_y+=rhoj*tdwy*mj/rhoj*(ptype_j==1);
						
						tpres+=mj/rhoj*presj*twij*(ptype_j==1);
						tdpres_x+=presj*tdwx*mj/rhoj*(ptype_j==1);
						tdpres_y+=presj*tdwy*mj/rhoj*(ptype_j==1);

						tflt_s+=mj/rhoj*twij*(ptype_j==1);

						// tux+=uxj*twij*mj/rhoj*(ptype_j==1 && buffer_type_j==0); 
						// tdux_x+=uxj*tdwx*mj/rhoj*(ptype_j==1 && buffer_type_j==0);
						// tdux_y+=uxj*tdwy*mj/rhoj*(ptype_j==1 && buffer_type_j==0);

						// tuy+=uyj*twij*mj/rhoj*(ptype_j==1 && buffer_type_j==0);
						// tduy_x+=uyj*tdwx*mj/rhoj*(ptype_j==1 && buffer_type_j==0);
						// tduy_y+=uyj*tdwy*mj/rhoj*(ptype_j==1 && buffer_type_j==0);

						// trho+=rhoj*twij*mj/rhoj*(ptype_j==1 && buffer_type_j==0);
						// tdrho_x+=rhoj*tdwx*mj/rhoj*(ptype_j==1 && buffer_type_j==0);
						// tdrho_y+=rhoj*tdwy*mj/rhoj*(ptype_j==1 && buffer_type_j==0);
					}
				}
			}
		}
	}
	
	if(P1[i].buffer_type!=Outlet){

		if (P1[i].buffer_type==Inlet) P1[i].pres=P3[i].Cm[0][0]*tpres+P3[i].Cm[0][1]*tdpres_x+P3[i].Cm[0][2]*tdpres_y;
		else 
		{
			//P1[i].rho=P3[i].Cm[0][0]*trho+P3[i].Cm[0][1]*tdrho_x+P3[i].Cm[0][2]*tdrho_y;
			//P1[i].pres=P3[i].Cm[0][0]*tpres+P3[i].Cm[0][1]*tdpres_x+P3[i].Cm[0][2]*tdpres_y;
			P1[i].pres=tflt_s*tpres;
		}
		// if(P1[i].buffer_type==Outlet){
		// 	dpres_x=P3[i].Cm[1][0]*tpres+P3[i].Cm[1][1]*tdpres_x+P3[i].Cm[1][2]*tdpres_y;
		// 	dpres_y=P3[i].Cm[2][0]*tpres+P3[i].Cm[2][1]*tdpres_x+P3[i].Cm[2][2]*tdpres_y;
		// 	P1[i].pres+=(xi-xgnode_i)*dpres_x + (yi-ygnode_i)*dpres_y;
		// }
		// P1[i].rho=trho/tflt_s;

		// P1[i].rho=P3[i].Cm[0][0]*trho+P3[i].Cm[0][1]*tdrho_x+P3[i].Cm[0][2]*tdrho_y;
		// drho_x=P3[i].Cm[1][0]*trho+P3[i].Cm[1][1]*tdrho_x+P3[i].Cm[1][2]*tdrho_y;
		// drho_y=P3[i].Cm[2][0]*trho+P3[i].Cm[2][1]*tdrho_x+P3[i].Cm[2][2]*tdrho_y;
		// P1[i].rho+=+((xi-xgnode_i)*drho_x + (yi-ygnode_i)*drho_y);
	} 
	
	if(P1[i].buffer_type==Outlet && tcount<=25000){
		P1[i].pres=P3[i].Cm[0][0]*tpres+P3[i].Cm[0][1]*tdpres_x+P3[i].Cm[0][2]*tdpres_y;
	} 

	// if(P1[i].buffer_type==Outlet) P1[i].rho=trho/tflt_s;
	// // P1[i].rho=P3[i].Cm[0][0]*trho+P3[i].Cm[0][1]*tdrho_x+P3[i].Cm[0][2]*tdrho_y;
	// // drho_x=P3[i].Cm[1][0]*trho+P3[i].Cm[1][1]*tdrho_x+P3[i].Cm[1][2]*tdrho_y;
	// // drho_y=P3[i].Cm[2][0]*trho+P3[i].Cm[2][1]*tdrho_x+P3[i].Cm[2][2]*tdrho_y;
	// //if(P1[i].buffer_type==Inlet) {P1[i].rho+=+(xi-xgnode_i)*drho_x + (yi-ygnode_i)*drho_y;}
	// //else if(P1[i].buffer_type==Outlet) {P1[i].rho+=+(xi-xgnode_i)*drho_x + (yi-ygnode_i)*drho_y;}
	// //else if(P1[i].buffer_type>Outlet) {P1[i].rho+=+(xi-xgnode_i)*drho_x + (yi-ygnode_i)*drho_y;}
	
	// // Pa12[i].concn=tbc1;
	// // dcdx=Pa13[i].inv_cm_yx*tbc1+Pa13[i].inv_cm_yy*tbc2+Pa13[i].inv_cm_yz*tbc3;
	// // dcdy=Pa13[i].inv_cm_zx*tbc1+Pa13[i].inv_cm_zy*tbc2+Pa13[i].inv_cm_zz*tbc3;
	// // Pa12[i].concn+=(xi-x_gnode_i)*dcdx + (yi-y_gnode_i)*dcdy;
	
	if ((k_open_boundary==1 && P1[i].buffer_type==Outlet)){
		// P1[i].ux=tux/tflt_s;
		// P1[i].ux=P3[i].Cm[0][0]*tux+P3[i].Cm[0][1]*tdux_x+P3[i].Cm[0][2]*tdux_y;
		// dux_x=P3[i].Cm[1][0]*tux+P3[i].Cm[1][1]*tdux_x+P3[i].Cm[1][2]*tdux_y;
		// dux_y=P3[i].Cm[2][0]*tux+P3[i].Cm[2][1]*tdux_x+P3[i].Cm[2][2]*tdux_y;
		// P1[i].ux+=(xi-xgnode_i)*dux_x + (yi-ygnode_i)*dux_y;
		
		// P1[i].uy=tuy/tflt_s;
		// P1[i].uy=P3[i].Cm[0][0]*tuy+P3[i].Cm[0][1]*tduy_x+P3[i].Cm[0][2]*tduy_y;
		// duy_x=P3[i].Cm[1][0]*tuy+P3[i].Cm[1][1]*tduy_x+P3[i].Cm[1][2]*tduy_y;
		// duy_y=P3[i].Cm[2][0]*tuy+P3[i].Cm[2][1]*tduy_x+P3[i].Cm[2][2]*tduy_y;
		// P1[i].uy+=(xi-xgnode_i)*duy_x + (yi-ygnode_i)*duy_y;
	}
}
////////////////////////////////////////////////////////////////////////

__host__ __device__ void penetration_box_3D_Dispersion(Real* xi_, Real* yi_, Real* zi_, Real* uxi_, Real* uyi_, Real* uzi_, Real x_b_max, Real x_b_min, Real y_b_max, Real y_b_min, Real z_b_max, Real z_b_min)
{
	// Real F_box;
	// Real x_b_max,x_b_min,y_b_max,y_b_min,z_b_max,z_b_min;

	Real xi=*xi_;
	Real yi=*yi_;
	Real zi=*zi_;
	Real uxi=*uxi_;
	Real uyi=*uyi_;
	Real uzi=*uzi_;

	// x_b_max=0.5;
	// x_b_min=0.3;
	// y_b_max=0.05;
	// y_b_min=-0.05;
	// z_b_max=0.1;
	// z_b_min=-1.0;


	// F_box=fmax(fmax(((xi-x_b_max)*(xi-x_b_min)),((yi-y_b_max)*(yi-y_b_min))),((zi-z_b_max)*(zi-z_b_min)));
	// if(F_box<=0) return;

	// Real cpx,cpy,cpz;
	// Real sgn_x,sgn_y,sgn_z,sgn_m;
	// Real nx_box,ny_box,nz_box;
	// //contact point
	// cpx=fmin(x_b_max,fmax(x_b_min,xi));
	// cpy=fmin(y_b_max,fmax(y_b_min,yi));
	// cpz=fmin(z_b_max,fmax(z_b_min,zi));
	// sgn_x=(cpx-xi)/(abs(cpx-xi)+1e-10);
	// sgn_y=(cpy-yi)/(abs(cpy-yi)+1e-10);
	// sgn_z=(cpz-zi)/(abs(cpy-zi)+1e-10);
	// sgn_m=sqrtf(sgn_x*sgn_x+sgn_y*sgn_y+sgn_z*sgn_z);
	// nx_box=sgn_x/(sgn_m+1e-10);
	// ny_box=sgn_y/(sgn_m+1e-10);
	// nz_box=sgn_z/(sgn_m+1e-10);

	// *xi_=cpx;
	// *yi_=cpy;
	// *zi_=cpz;
	// *uxi_=uxi-2*(uxi*nx_box+uyi*ny_box+uzi*nz_box)*nx_box;
	// *uyi_=uyi-2*(uxi*nx_box+uyi*ny_box+uzi*nz_box)*ny_box;
	// *uzi_=uzi-2*(uxi*nx_box+uyi*ny_box+uzi*nz_box)*nz_box;

	Real min_dist;

	//min_dist = fmin(abs(xi-x_b_max),abs(xi-x_b_min),abs(yi-y_b_max),abs(yi-y_b_min),abs(zi-z_b_max),abs(zi-z_b_min));
	min_dist = fmin(fmin(abs(xi-x_b_max),abs(xi-x_b_min)),fmin(fmin(abs(yi-y_b_max),abs(yi-y_b_min)),fmin(abs(zi-z_b_max),abs(zi-z_b_min))));

	if(min_dist==(xi-x_b_max)) {
		*xi_=x_b_max;
		*yi_=yi;
		*zi_=zi;
		*uxi_=-uxi;
		*uyi_=uyi;
		*uzi_=uzi;
	}
	else if(min_dist==(xi-x_b_min)) {
		*xi_=x_b_min;
		*yi_=yi;
		*zi_=zi;
		*uxi_=-uxi;
		*uyi_=uyi;
		*uzi_=uzi;
	}
	else if(min_dist==(yi-y_b_max)) {
		*xi_=xi;
		*yi_=y_b_max;
		*zi_=zi;
		*uxi_=uxi;
		*uyi_=-uyi;
		*uzi_=uzi;
	}
	else if(min_dist==(yi-y_b_min)) {
		*xi_=xi;
		*yi_=y_b_min;
		*zi_=zi;
		*uxi_=uxi;
		*uyi_=-uyi;
		*uzi_=uzi;
	}
	else if(min_dist==(zi-z_b_max)) {
		*xi_=xi;
		*yi_=yi;
		*zi_=z_b_max;
		*uxi_=uxi;
		*uyi_=uyi;
		*uzi_=-uzi;
	}
	else if(min_dist==(zi-z_b_min)) {
		*xi_=xi;
		*yi_=yi;
		*zi_=z_b_min;
		*uxi_=uxi;
		*uyi_=uyi;
		*uzi_=-uzi;
	}





}

__global__ void KERNEL_penetration_box_3D(part1*P1)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;

	if(i>=k_num_part2) return;
	if(P1[i].i_type>i_type_crt) return;


	Real xbmax=0.5;
	Real xbmin=0.3;
	Real ybmax=2.0;
	Real ybmin=-2.0;
	Real zbmax=0.1;
	Real zbmin=-2.0;

	// uint_t p_type_i;
	// p_type_i=P1[i].p_type;
	//if(p_type_i>0) return;

	Real xi,yi,zi,uxi,uyi,uzi;

	xi=P1[i].x;
	yi=P1[i].y;
	zi=P1[i].z;
	uxi=P1[i].ux;
	uyi=P1[i].uy;
	uzi=P1[i].uz;

	if (xi > xbmax) return;
	if (xi < xbmin) return;
	if (yi > ybmax) return;
	if (yi < ybmin) return;
	if (zi > zbmax) return;
	if (zi < zbmin) return;

	penetration_box_3D_Dispersion(&xi, &yi, &zi, &uxi, &uyi, &uzi, xbmax, xbmin, ybmax, ybmin, zbmax, zbmin);
	P1[i].x=xi;
	P1[i].y=yi;
	P1[i].z=zi;
	P1[i].ux=uxi;
	P1[i].uy=uyi;
	P1[i].uz=uzi;

}
