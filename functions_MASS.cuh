////////////////////////////////////////////////////////////////////////
__global__ void KERNEL_clc_mass_sum2D(int_t*g_str,int_t*g_end,part1*P1,part1*TP1,part2*P2)
{
	int_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type>i_type_crt) return;

	int_t icell,jcell;
	Real xi,yi;
	Real search_range,tmp_h,tmp_A,tmp_R;

	tmp_h=P1[i].h;
	tmp_A=calc_tmpA(tmp_h);
	search_range=k_search_kappa*tmp_h;	// search range

	xi=TP1[i].x;
	yi=TP1[i].y;

	// calculate I,J,K in cell
	if((k_x_max==k_x_min)){icell=0;}
	else{icell=min(floor((xi-k_x_min)/(k_x_max-k_x_min)*k_NI),k_NI-1);}
	if((k_y_max==k_y_min)){jcell=0;}
	else{jcell=min(floor((yi-k_y_min)/(k_y_max-k_y_min)*k_NJ),k_NJ-1);}
	// out-of-range handling
	if(icell<0) icell=0;	if(jcell<0) jcell=0;

	tmp_R=0.0;
	for(int_t y=-1;y<=1;y++){
		for(int_t x=-1;x<=1;x++){
			// int_t k=(icell+x)+k_NI*(jcell+y);
			int_t k=idx_cell(icell+x,jcell+y,0);

			if(((icell+x)<0)||((icell+x)>(k_NI-1))||((jcell+y)<0)||((jcell+y)>(k_NJ-1))) continue;
			if(g_str[k]!=cu_memset){
				int_t fend=g_end[k];
				for(int_t j=g_str[k];j<fend;j++){
					Real xj,yj,tdist;
					xj=TP1[j].x;
					yj=TP1[j].y;

					tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj));
					if(tdist<search_range){
						Real twij,mj;
						twij=calc_kernel_wij(tmp_A,tmp_h,tdist);
						mj=P1[j].m;
						tmp_R+=mj*twij;
					}
				}
			}
		}
	}
	// TP1[i].rho=tmp_R/P1[i].flt_s;
	P1[i].rho=tmp_R/P1[i].flt_s;
}
////////////////////////////////////////////////////////////////////////
__global__ void KERNEL_clc_mass_sum3D(int_t*g_str,int_t*g_end,part1*P1,part1*TP1,part2*P2)
{
	int_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type>i_type_crt) return;

	int_t icell,jcell,kcell;
	Real xi,yi,zi;

	Real search_range,tmp_h,tmp_A,tmp_R;

	tmp_h=P1[i].h;
	tmp_A=calc_tmpA(tmp_h);
	search_range=k_search_kappa*tmp_h;	// search range

	xi=TP1[i].x;
	yi=TP1[i].y;
	zi=TP1[i].z;

	// calculate I,J,K in cell
	if((k_x_max==k_x_min)){icell=0;}
	else{icell=min(floor((xi-k_x_min)/(k_x_max-k_x_min)*k_NI),k_NI-1);}
	if((k_y_max==k_y_min)){jcell=0;}
	else{jcell=min(floor((yi-k_y_min)/(k_y_max-k_y_min)*k_NJ),k_NJ-1);}
	if((k_z_max==k_z_min)){kcell=0;}
	else{kcell=min(floor((zi-k_z_min)/(k_z_max-k_z_min)*k_NK),k_NK-1);}
	// out-of-range handling
	if(icell<0) icell=0;	if(jcell<0) jcell=0;	if(kcell<0) kcell=0;

	tmp_R=0.0;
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
						xj=TP1[j].x;
						yj=TP1[j].y;
						zj=TP1[j].z;

						tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj)+(zi-zj)*(zi-zj));
						if(tdist<search_range){
							Real twij,mj;
							twij=calc_kernel_wij(tmp_A,tmp_h,tdist);
							mj=P1[j].m;
							tmp_R+=mj*twij;
						}
					}
				}
			}
		}
	}
	P1[i].rho=tmp_R/P1[i].flt_s;
	// TP1[i].rho=tmp_R/P1[i].flt_s;
}
////////////////////////////////////////////////////////////////////////
__global__ void KERNEL_clc_mass_sum_norm2D(int_t*g_str,int_t*g_end,part1*P1,part2*P2)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type>i_type_crt) return;
	
	Real tmp_h=P1[i].h;
	if(k_open_boundary>0 && P1[i].buffer_type>0) return; 

	int_t icell,jcell;
	Real xi,yi;
	Real rho_ref_i;
	Real search_range,tmp_A,tmp_R;

	tmp_h=P1[i].h;
	tmp_A=calc_tmpA(tmp_h);
	search_range=k_search_kappa*tmp_h;	// search range

	xi=P1[i].x;
	yi=P1[i].y;
	rho_ref_i=P2[i].rho_ref;
	
	// calculate I,J,K in cell
	if((k_x_max==k_x_min)){icell=0;}
	else{icell=min(floor((xi-k_x_min)/(k_x_max-k_x_min)*k_NI),k_NI-1);}
	if((k_y_max==k_y_min)){jcell=0;}
	else{jcell=min(floor((yi-k_y_min)/(k_y_max-k_y_min)*k_NJ),k_NJ-1);}
	// out-of-range handling
	if(icell<0) icell=0;	if(jcell<0) jcell=0;

	tmp_R=0.0;
	for(int_t y=-1;y<=1;y++){
		for(int_t x=-1;x<=1;x++){
			// int_t k=(icell+x)+k_NI*(jcell+y);
			int_t k=idx_cell(icell+x,jcell+y,0);
			if (k<0) continue;
			if(((icell+x)<0)||((icell+x)>(k_NI-1))||((jcell+y)<0)||((jcell+y)>(k_NJ-1))) continue;
			if(g_str[k]!=cu_memset){
				int_t fend=g_end[k];
				for(int_t j=g_str[k];j<fend;j++){
					Real xj,yj,tdist;

					xj=P1[j].x;
					yj=P1[j].y;

					tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj));
					if(tdist<search_range){
						Real twij,mj,rho_ref_j;
						twij=calc_kernel_wij(tmp_A,tmp_h,tdist);
						mj=P1[j].m;
						rho_ref_j=P2[j].rho_ref;
						tmp_R+=(mj/rho_ref_j)*twij;

						//printf("rho_ref= %f m= %f wij= %f \n", rho_ref_j, mj, twij);
					}
				}
			}
		}
	}
	P1[i].rho=rho_ref_i*tmp_R/P1[i].flt_s;
}
////////////////////////////////////////////////////////////////////////
__global__ void KERNEL_clc_mass_sum_norm3D(int_t*g_str,int_t*g_end,part1*P1,part2*P2)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type>i_type_crt) return;
	if(k_open_boundary>0 && P1[i].buffer_type>0) return; 


	int_t icell,jcell,kcell;
	Real xi,yi,zi;
	Real rho_ref_i;
	Real search_range,tmp_h,tmp_A,tmp_R;

	tmp_h=P1[i].h;
	tmp_A=calc_tmpA(tmp_h);
	search_range=k_search_kappa*tmp_h;	// search range

	xi=P1[i].x;
	yi=P1[i].y;
	zi=P1[i].z;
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

	tmp_R=0.0;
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
						xj=P1[j].x;
						yj=P1[j].y;
						zj=P1[j].z;

						tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj)+(zi-zj)*(zi-zj));
						if(tdist<search_range){
							Real twij,mj,rho_ref_j;
							twij=calc_kernel_wij(tmp_A,tmp_h,tdist);
							mj=P1[j].m;
							rho_ref_j=P2[j].rho_ref;
							tmp_R+=(mj/rho_ref_j)*twij;
						}
					}
				}
			}
		}
	}
	P1[i].rho=rho_ref_i*tmp_R/P1[i].flt_s;
}
////////////////////////////////////////////////////////////////////////
__global__ void KERNEL_clc_reference_density(part1*P1,part2*P2)
{
	int_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type==3) return;

	Real m,h;

	m=P1[i].m;
	h=P1[i].h;
	P2[i].rho_ref=m/pow(h/h_coeff,k_dim);  //reference_density2(tp_type,ttemp,m,h,k_dim);
}
////////////////////////////////////////////////////////////////////////
__global__ void KERNEL_renormalization_norm2D(int_t*g_str,int_t*g_end,part1*P1,part2*P2,part3*P3)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type>i_type_crt) return;
	if(k_open_boundary>0 && P1[i].buffer_type>0) return; 

	int_t buffer_type_i=P1[i].buffer_type;
	int_t icell,jcell;
	Real xi,yi;
	Real rho_ref_i;
	Real search_range,tmp_h,tmp_A;
	Real tmpn,tmpd;

	tmp_h=P1[i].h;
	tmp_A=calc_tmpA(tmp_h);
	search_range=k_search_kappa*tmp_h;	// search range

	xi=P1[i].x;
	yi=P1[i].y;
	rho_ref_i=P2[i].rho_ref;
	if(buffer_type_i==1) yi=2*L2-yi;
	if(buffer_type_i==2) yi=2*L3-yi;

	// calculate I,J,K in cell
	if((k_x_max==k_x_min)){icell=0;}
	else{icell=min(floor((xi-k_x_min)/(k_x_max-k_x_min)*k_NI),k_NI-1);}
	if((k_y_max==k_y_min)){jcell=0;}
	else{jcell=min(floor((yi-k_y_min)/(k_y_max-k_y_min)*k_NJ),k_NJ-1);}
	// out-of-range handling
	if(icell<0) icell=0;	if(jcell<0) jcell=0;

	tmpn=tmpd=0.0;
	for(int_t y=-1;y<=1;y++){
		for(int_t x=-1;x<=1;x++){
			// int_t k=(icell+x)+k_NI*(jcell+y);
			int_t k=idx_cell(icell+x,jcell+y,0);

			if(((icell+x)<0)||((icell+x)>(k_NI-1))||((jcell+y)<0)||((jcell+y)>(k_NJ-1))) continue;
			if(g_str[k]!=cu_memset){
				int_t fend=g_end[k];
				for(int_t j=g_str[k];j<fend;j++){
					Real xj,yj,tdist;
					int_t buffer_type_j=P1[j].buffer_type;

					xj=P1[j].x;
					yj=P1[j].y;

					tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj));
					if(tdist<search_range){
						Real twij,mj,rho0j,rho_ref_j;
						twij=calc_kernel_wij(tmp_A,tmp_h,tdist);
						mj=P1[j].m;
						rho0j=P2[j].rho0;
						rho_ref_j=P2[j].rho_ref;

						tmpn+=rho_ref_i*(mj/rho_ref_j)*twij;
						tmpd+=(mj/rho0j)*twij;
					}
				}
			}
		}
	}
	P2[i].rho0=tmpn/tmpd;
	P3[i].drho=0.0;
	//P1[i].rho=tmpn/tmpd;
}
////////////////////////////////////////////////////////////////////////
__global__ void KERNEL_renormalization_norm3D(int_t*g_str,int_t*g_end,part1*P1,part2*P2,part3*P3)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type>i_type_crt) return;
	if(k_open_boundary>0 && P1[i].buffer_type>0) return; 

	int_t icell,jcell,kcell;
	Real xi,yi,zi;
	Real rho_ref_i;
	Real search_range,tmp_h,tmp_A;
	Real tmpn,tmpd;

	tmp_h=P1[i].h;
	tmp_A=calc_tmpA(tmp_h);
	search_range=k_search_kappa*tmp_h;	// search range

	xi=P1[i].x;
	yi=P1[i].y;
	zi=P1[i].z;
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

	tmpn=tmpd=0.0;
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
							Real twij,mj,rho0j,rho_ref_j;
							twij=calc_kernel_wij(tmp_A,tmp_h,tdist);

							mj=P1[j].m;
							rho0j=P2[j].rho0;
							rho_ref_j=P2[j].rho_ref;

							tmpn+=rho_ref_i*(mj/rho_ref_j)*twij;
							tmpd+=(mj/rho0j)*twij;
						}
					}
				}
			}
		}
	}
	P2[i].rho0=tmpn/tmpd;
	P3[i].drho=0.0;
	//P1[i].rho=tmpn/tmpd;
}
////////////////////////////////////////////////////////////////////////
__global__ void KERNEL_clc_continuity_norm2D(int_t*g_str,int_t*g_end,part1*P1,part2*P2,part3*P3)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type>i_type_crt) return;
	if(k_open_boundary>0 && P1[i].buffer_type>0) return; 

    int_t buffer_type_i=P1[i].buffer_type;
	int_t icell,jcell;
	Real xi,yi,uxi,uyi;
	Real rhoi;
	Real grad_rhoxi,grad_rhoyi;
	Real search_range,tmp_h,tmp_A;
	Real tmpx,tmpy,tmp_R;
	int_t p_type_i;

	p_type_i=P1[i].p_type;
	xi=P1[i].x;
	yi=P1[i].y;
	

	uxi=P1[i].ux*(p_type_i>0);
	uyi=P1[i].uy*(p_type_i>0);
	rhoi=P1[i].rho;
	tmp_h=P1[i].h;
	grad_rhoxi=P1[i].grad_rhox;
	grad_rhoyi=P1[i].grad_rhoy;
	tmp_A=calc_tmpA(tmp_h);
	search_range=k_search_kappa*tmp_h;

	// calculate I,J,K in cell
	if((k_x_max==k_x_min)){icell=0;}
	else{icell=min(floor((xi-k_x_min)/(k_x_max-k_x_min)*k_NI),k_NI-1);}
	if((k_y_max==k_y_min)){jcell=0;}
	else{jcell=min(floor((yi-k_y_min)/(k_y_max-k_y_min)*k_NJ),k_NJ-1);}
	// out-of-range handling
	if(icell<0) icell=0;	if(jcell<0) jcell=0;

	tmpx=tmpy=tmp_R=0.0;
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
						Real mj,tdwx,tdwy,uxj,uyj,rhoj,grad_rhoxj,grad_rhoyj,phi_ij,tmprho,tmpr;
						int_t p_type_j;
						Real tdwij=calc_kernel_dwij(tmp_A,tmp_h,tdist);

						p_type_j=P1[j].p_type;

						mj=P1[j].m;
						rhoj=P1[j].rho;
						uxj=P1[j].ux*(p_type_j>0);
						uyj=P1[j].uy*(p_type_j>0);
						grad_rhoxj=P1[j].grad_rhox;
						grad_rhoyj=P1[j].grad_rhoy;
						tmpr=0.0;

						tdwx=tdwij*(xi-xj)/tdist;
						tdwy=tdwij*(yi-yj)/tdist;

						if(k_kgc_solve>0){
							Real twij=calc_kernel_wij(tmp_A,tmp_h,tdist);
							apply_gradient_correction_2D(P3[i].Cm,twij,tdwx,tdwy,&tdwx,&tdwy);
						}

						tmprho=mj*(rhoi/rhoj);
						tmpx+=(uxi-uxj)*tmprho*tdwx;
						tmpy+=(uyi-uyj)*tmprho*tdwy;
						if(k_delSPH_solve>0) {
							phi_ij=(grad_rhoxi+grad_rhoxj)*(xj-xi);
							phi_ij+=(grad_rhoyi+grad_rhoyj)*(yj-yi);
							phi_ij=(-0.5*phi_ij)*(k_delSPH_solve==Antuono)+(rhoj-rhoi);
							tmpr=-2*delta*tmp_h*k_soundspeed*(mj/rhoj);
							tmpr*=phi_ij*tdwij/tdist;
							tmp_R+=tmpr;
						}
					}
				}
			}
		}
	}
	P3[i].drho=(tmpx+tmpy)*(rhoi/P2[i].rho_ref)+tmp_R*(k_delSPH_solve>0);

	//printf("%f %f %f \n", tmpx, tmpy, tmp_R);
}
////////////////////////////////////////////////////////////////////////
__global__ void KERNEL_clc_continuity_norm3D(int_t*g_str,int_t*g_end,part1*P1,part2*P2,part3*P3)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type>i_type_crt) return;
	if(k_open_boundary>0 && P1[i].buffer_type>0) return; 

	int_t icell,jcell,kcell;
	Real xi,yi,zi;
	Real rhoi;
	Real grad_rhoxi,grad_rhoyi,grad_rhozi;
	Real uxi,uyi,uzi;
	Real search_range,tmp_h,tmp_A;
	Real tmpx,tmpy,tmpz,tmp_R;
	int p_type_i;

	p_type_i=P1[i].p_type;

	xi=P1[i].x;
	yi=P1[i].y;
	zi=P1[i].z;
	uxi=P1[i].ux*(p_type_i>0);
	uyi=P1[i].uy*(p_type_i>0);
	uzi=P1[i].uz*(p_type_i>0);
	rhoi=P1[i].rho;

	grad_rhoxi=P1[i].grad_rhox;
	grad_rhoyi=P1[i].grad_rhoy;
	grad_rhozi=P1[i].grad_rhoz;
	tmp_h=P1[i].h;
	tmp_A=calc_tmpA(tmp_h);
	search_range=k_search_kappa*tmp_h;

	// calculate I,J,K in cell
	if((k_x_max==k_x_min)){icell=0;}
	else{icell=min(floor((xi-k_x_min)/(k_x_max-k_x_min)*k_NI),k_NI-1);}
	if((k_y_max==k_y_min)){jcell=0;}
	else{jcell=min(floor((yi-k_y_min)/(k_y_max-k_y_min)*k_NJ),k_NJ-1);}
	if((k_z_max==k_z_min)){kcell=0;}
	else{kcell=min(floor((zi-k_z_min)/(k_z_max-k_z_min)*k_NK),k_NK-1);}
	// out-of-range handling
	if(icell<0) icell=0;	if(jcell<0) jcell=0;	if(kcell<0) kcell=0;

	tmpx=tmpy=tmpz=tmp_R=0.0;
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
						int p_type_j;
						xj=P1[j].x;
						yj=P1[j].y;
						zj=P1[j].z;
						p_type_j=P1[j].p_type;

						tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj)+(zi-zj)*(zi-zj))+1e-20;
						if(tdist<search_range){
							Real mj,tdwx,tdwy,tdwz,rhoj,uxj,uyj,uzj,tmprho,grad_rhoxj,grad_rhoyj,grad_rhozj,phi_ij,tmpr;

							Real tdwij=calc_kernel_dwij(tmp_A,tmp_h,tdist);

							grad_rhoxj=P1[j].grad_rhox;
							grad_rhoyj=P1[j].grad_rhoy;
							grad_rhozj=P1[j].grad_rhoz;

							tdwx=tdwij*(xi-xj)/tdist;
							tdwy=tdwij*(yi-yj)/tdist;
							tdwz=tdwij*(zi-zj)/tdist;

							if(k_kgc_solve>0){
								Real twij=calc_kernel_wij(tmp_A,tmp_h,tdist);
								apply_gradient_correction_3D(P3[i].Cm,twij,tdwx,tdwy,tdwz,&tdwx,&tdwy,&tdwz);
							}

						  mj=P1[j].m;
							uxj=P1[j].ux*(p_type_j>0);
							uyj=P1[j].uy*(p_type_j>0);
							uzj=P1[j].uz*(p_type_j>0);
							rhoj=P1[j].rho;
							tmprho=mj*(rhoi/rhoj);
							tmpx+=(uxi-uxj)*tmprho*tdwx;
							tmpy+=(uyi-uyj)*tmprho*tdwy;
							tmpz+=(uzi-uzj)*tmprho*tdwz;

							if(k_delSPH_solve>0) {
								phi_ij=(grad_rhoxi+grad_rhoxj)*(xj-xi);
								phi_ij+=(grad_rhoyi+grad_rhoyj)*(yj-yi);
								phi_ij+=(grad_rhozi+grad_rhozj)*(zj-zi);
								phi_ij=(-0.5*phi_ij)*(k_delSPH_solve==Antuono)+(rhoj-rhoi);
								tmpr=-2*delta*tmp_h*k_soundspeed*(mj/rhoj);
								tmpr*=phi_ij*tdwij/tdist;
								tmp_R+=tmpr;
							}

						}
					}
				}
			}
		}
	}
	P3[i].drho=(tmpx+tmpy+tmpz)*(rhoi/P2[i].rho_ref)+tmp_R*(k_delSPH_solve>0);
}
////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////
__global__ void KERNEL_clc_density_renormalization_norm2D(int_t*g_str,int_t*g_end,part1*P1,part1*TP1,part2*P2)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type>i_type_crt) return;
	if(k_open_boundary>0 && P1[i].buffer_type>0) return; 
	//if(k_open_boundary>0 && P1[i].p_type==0 && (P1[i].y<=L2 || P1[i].y>=L3)) return; 

	int_t icell,jcell;
	Real xi,yi;
	Real rho_ref_i;
	Real search_range,tmp_h,tmp_A;
	Real tmpn,tmpd;

	tmp_h=P1[i].h;
	tmp_A=calc_tmpA(tmp_h);
	search_range=k_search_kappa*tmp_h;	// search range

	xi=TP1[i].x;
	yi=TP1[i].y;
	rho_ref_i=P2[i].rho_ref;

	// calculate I,J,K in cell
	if((k_x_max==k_x_min)){icell=0;}
	else{icell=min(floor((xi-k_x_min)/(k_x_max-k_x_min)*k_NI),k_NI-1);}
	if((k_y_max==k_y_min)){jcell=0;}
	else{jcell=min(floor((yi-k_y_min)/(k_y_max-k_y_min)*k_NJ),k_NJ-1);}
	// out-of-range handling
	if(icell<0) icell=0;	if(jcell<0) jcell=0;

	tmpn=tmpd=0.0;
	for(int_t y=-1;y<=1;y++){
		for(int_t x=-1;x<=1;x++){
			// int_t k=(icell+x)+k_NI*(jcell+y);
			int_t k=idx_cell(icell+x,jcell+y,0);

			if(((icell+x)<0)||((icell+x)>(k_NI-1))||((jcell+y)<0)||((jcell+y)>(k_NJ-1))) continue;
			if(g_str[k]!=cu_memset){
				int_t fend=g_end[k];
				for(int_t j=g_str[k];j<fend;j++){
					Real xj,yj,tdist;
					xj=TP1[j].x;
					yj=TP1[j].y;

					tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj));
					if(tdist<search_range){
						Real twij,mj,rhoj,rho_ref_j;
						twij=calc_kernel_wij(tmp_A,tmp_h,tdist);
						mj=P1[j].m;
						rhoj=TP1[j].rho;
						rho_ref_j=P2[j].rho_ref;

						tmpn+=rho_ref_i*(mj/rho_ref_j)*twij;
						tmpd+=(mj/rhoj)*twij;
					}
				}
			}
		}
	}
	TP1[i].rho=tmpn/tmpd;
	//P1[i].rho=tmpn/tmpd;
}
////////////////////////////////////////////////////////////////////////
__global__ void KERNEL_clc_density_renormalization_norm3D(int_t*g_str,int_t*g_end,part1*P1,part1*TP1,part2*P2)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type>i_type_crt) return;

	int_t icell,jcell,kcell;
	Real xi,yi,zi;
	Real rho_ref_i;
	Real search_range,tmp_h,tmp_A;
	Real tmpn,tmpd;

	tmp_h=P1[i].h;
	tmp_A=calc_tmpA(tmp_h);
	search_range=k_search_kappa*tmp_h;	// search range

	xi=TP1[i].x;
	yi=TP1[i].y;
	zi=TP1[i].z;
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

	tmpn=tmpd=0.0;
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
						xj=TP1[j].x;
						yj=TP1[j].y;
						zj=TP1[j].z;

						tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj)+(zi-zj)*(zi-zj));
						if(tdist<search_range){
							Real twij,mj,rhoj,rho_ref_j;
							twij=calc_kernel_wij(tmp_A,tmp_h,tdist);

							mj=P1[j].m;
							rhoj=TP1[j].rho;
							rho_ref_j=P2[j].rho_ref;

							tmpn+=rho_ref_i*(mj/rho_ref_j)*twij;
							tmpd+=(mj/rhoj)*twij;
						}
					}
				}
			}
		}
	}
	TP1[i].rho=tmpn/tmpd;
	//P1[i].rho=tmpn/tmpd;
}


__global__ void KERNEL_clc_mass_sum_Dispersion3D(int_t*g_str,int_t*g_end,part1*P1,part2*P2)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type>i_type_crt) return;
	if(k_open_boundary>0 && P1[i].buffer_type>0) return; 


	int_t icell,jcell,kcell;
	Real xi,yi,zi;
	Real rho_ref_i;
	Real search_range,tmp_h,tmp_A,tmp_R;

	tmp_h=P1[i].h;
	tmp_A=calc_tmpA(tmp_h);
	search_range=k_search_kappa*tmp_h;	// search range

	xi=P1[i].x;
	yi=P1[i].y;
	zi=P1[i].z;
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

	tmp_R=0.0;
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
						xj=P1[j].x;
						yj=P1[j].y;
						zj=P1[j].z;

						tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj)+(zi-zj)*(zi-zj));
						if(tdist<search_range){
							Real twij,mj,rho_ref_j;
							twij=calc_kernel_wij(tmp_A,tmp_h,tdist);
							mj=P1[j].m;
							rho_ref_j=P2[j].rho_ref;
							tmp_R+=(mj/rho_ref_j)*twij;
						}
					}
				}
			}
		}
	}
	P1[i].rho=rho_ref_i*tmp_R/P1[i].flt_s;
}
