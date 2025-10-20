// ////////////////////////////////////////////////////////////////////////
// __global__ void KERNEL_copy_pressure(part1*P1)
// {
// 	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
// 	if(i>=k_num_part2) return;
// 	if(P1[i].i_type!=3) return;
//
// 	P1[i].pres=P1[i].pres_ave;
// }
// ////////////////////////////////////////////////////////////////////////
// __global__ void KERNEL_clc_pressure_average_2D(int_t*g_str,int_t*g_end,part1*P1)
// {
// 	int_t i=threadIdx.x+blockIdx.x*blockDim.x;
// 	if(i>=k_num_part2) return;
// 	if(P1[i].i_type==3) return;
//
// 	int_t icell,jcell;
// 	Real xi,yi;
// 	Real tmp_h,tmp_A,tmp_R,search_range;
//
// 	xi=P1[i].x;
// 	yi=P1[i].y;
//
// 	tmp_h=P1[i].h;
// 	tmp_A=calc_tmpA(tmp_h);
// 	search_range=k_search_kappa*tmp_h;	// search range
//
// 	// calculate I,J,K in cell
// 	if((k_x_max==k_x_min)){icell=0;}
// 	else{icell=min(floor((xi-k_x_min)/(k_x_max-k_x_min)*k_NI),k_NI-1);}
// 	if((k_y_max==k_y_min)){jcell=0;}
// 	else{jcell=min(floor((yi-k_y_min)/(k_y_max-k_y_min)*k_NJ),k_NJ-1);}
// 	// out-of-range handling
// 	if(icell<0) icell=0;	if(jcell<0) jcell=0;
//
// 	tmp_R=0.0;
// 	for(int_t y=-1;y<=1;y++){
// 		for(int_t x=-1;x<=1;x++){
// 			int_t k=(icell+x)+k_NI*(jcell+y);
// 			if(k<0||k>=k_num_cells-1) continue;
// 			if(g_str[k]!=cu_memset){
// 				int_t fend=g_end[k];
// 				for(int_t j=g_str[k];j<fend;j++){
// 					Real xj,yj,tdist;
// 					xj=P1[j].x;
// 					yj=P1[j].y;
//
// 					tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj));
// 					if(tdist<search_range){
// 						Real tmp_wij,mj,rhoj,pj;
// 						tmp_wij=calc_kernel_wij(tmp_A,tmp_h,tdist);
// 						mj=P1[j].m;
// 						rhoj=P1[j].rho;
// 						pj=P1[j].pres;
//
// 						tmp_R+=mj/rhoj*pj*tmp_wij;
// 					}
// 				}
// 			}
// 		}
// 	}
// 	P1[i].flt_s=tmp_R;
// }
// ////////////////////////////////////////////////////////////////////////
// __global__ void KERNEL_clc_pressure_average_3D(int_t*g_str,int_t*g_end,part1*P1)
// {
// 	int_t i=threadIdx.x+blockIdx.x*blockDim.x;
// 	if(i>=k_num_part2) return;
// 	if(P1[i].i_type==3) return;
//
// 	int_t icell,jcell,kcell;
// 	Real xi,yi,zi;
// 	Real tmp_h,tmp_A,tmp_R,search_range;
//
// 	xi=P1[i].x;
// 	yi=P1[i].y;
// 	zi=P1[i].z;
//
// 	tmp_h=P1[i].h;
// 	tmp_A=calc_tmpA(tmp_h);
// 	search_range=k_search_kappa*tmp_h;	// search range
//
// 	// calculate I,J,K in cell
// 	if((k_x_max==k_x_min)){icell=0;}
// 	else{icell=min(floor((xi-k_x_min)/(k_x_max-k_x_min)*k_NI),k_NI-1);}
// 	if((k_y_max==k_y_min)){jcell=0;}
// 	else{jcell=min(floor((yi-k_y_min)/(k_y_max-k_y_min)*k_NJ),k_NJ-1);}
// 	if((k_z_max==k_z_min)){kcell=0;}
// 	else{kcell=min(floor((zi-k_z_min)/(k_z_max-k_z_min)*k_NK),k_NK-1);}
// 	// out-of-range handling
// 	if(icell<0) icell=0;	if(jcell<0) jcell=0;	if(kcell<0) kcell=0;
//
// 	tmp_R=0.0;
// 	for(int_t z=-1;z<=1;z++){
// 		for(int_t y=-1;y<=1;y++){
// 			for(int_t x=-1;x<=1;x++){
// 				int_t k=(icell+x)+k_NI*(jcell+y)+k_NI*k_NJ*(kcell+z);
// 				if(k<0||k>=k_num_cells-1) continue;
// 				if(g_str[k]!=cu_memset){
// 					int_t fend=g_end[k];
// 					for(int_t j=g_str[k];j<fend;j++){
// 						Real xj,yj,zj,tdist;
// 						xj=P1[j].x;
// 						yj=P1[j].y;
// 						zj=P1[j].z;
//
// 						tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj)+(zi-zj)*(zi-zj));
// 						if(tdist<search_range){
// 							Real tmp_wij,mj,rhoj,pj;
// 							tmp_wij=calc_kernel_wij(tmp_A,tmp_h,tdist);
// 							mj=P1[j].m;
// 							rhoj=P1[j].rho;
// 							pj=P1[j].pres;
// 							tmp_R+=mj/rhoj*pj*tmp_wij;
// 						}
// 					}
// 				}
// 			}
// 		}
// 	}
// 	P1[i].pres_ave=tmp_R;
// }
////////////////////////////////////////////////////////////////////////
// calcuate normal gradient vector for two-phase flow surface tension model (2017.04.20 jyb)
__global__ void KERNEL_clc_normal_gradient_c2D(int_t inout,int_t*g_str,int_t*g_end,part1*P1,part3*P3)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type!=inout) return;

	int_t ptypei;
	int_t icell,jcell;
	Real xi,yi;
	Real cci,mi,rhoi;
	Real tmpx,tmpy;
	Real tmpnx,tmpny;
	Real search_range,tmp_h,tmp_A;

	ptypei=P1[i].p_type;
	xi=P1[i].x;
	yi=P1[i].y;
	cci=P3[i].cc;

	// KERNEL_clc_normal_gradient2D ---------------
	mi=P1[i].m;
	rhoi=P1[i].rho;
	//---------------------------------------------

	tmp_h=P1[i].h;
	tmp_A=calc_tmpA(tmp_h);
	search_range=k_search_kappa*tmp_h;

	// calculate I,J,K in cell
	if((k_x_max==k_x_min)){icell=0;}
	else{icell=min(floor((xi-k_x_min)/(k_x_max-k_x_min)*k_NI),k_NI-1);}
	if((k_y_max==k_y_min)){jcell=0;}
	else{jcell=min(floor((yi-k_y_min)/(k_y_max-k_y_min)*k_NJ),k_NJ-1);}
	// out-of-range handling
	if(icell<0) icell=0;	if(jcell<0) jcell=0;

	tmpx=tmpy=0.0;
	tmpnx=tmpny=0.0;

	for(int_t y=-1;y<=1;y++){
		for(int_t x=-1;x<=1;x++){
			// int_t k=(icell+x)+k_NI*(jcell+y);
			int_t k=idx_cell(icell+x,jcell+y,0);

			if(k<0||k>=k_num_cells-1) continue;
			if(g_str[k]!=cu_memset){
				int_t fend=g_end[k];
				for(int_t j=g_str[k];j<fend;j++){
					Real xj,yj,tdist; //rr
					xj=P1[j].x;
					yj=P1[j].y;

					tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj));
					if(tdist>0&&tdist<search_range){
						Real tdwij,mj,rhoj,ccj,C_s;
						tdwij=calc_kernel_dwij(tmp_A,tmp_h,tdist);

						mj=P1[j].m;
						rhoj=P1[j].rho;
						ccj=P3[j].cc;

						C_s=(mj/rhoj)*(ccj-cci)*(ptypei==P1[j].p_type)*tdwij/tdist;
						tmpx+=C_s*(xj-xi);
						tmpy+=C_s*(yj-yi);

						// KERNEL_clc_normal_gradient3D ---------------
						Real nC_s,nC_sx,nC_sy,nC_st;
						nC_s=(ptypei!=P1[j].p_type);

						nC_st=nC_s*((mi/rhoi)*(mi/rhoi)+(mj/rhoj)*(mj/rhoj));
						nC_st*=(rhoi/(rhoi+rhoj))*(rhoi/mi)*tdwij;

						nC_sx=nC_st*(xj-xi)/tdist;
						nC_sy=nC_st*(yj-yi)/tdist;

						tmpnx+=nC_sx;
						tmpny+=nC_sy;
						//---------------------------------------------


					}
				}
			}
		}
	}
	P3[i].nx_c=tmpx;
	P3[i].ny_c=tmpy;
	Real tmpnmg=sqrt(tmpx*tmpx+tmpy*tmpy);
	P3[i].nmag_c=tmpnmg;
	if(tmpnmg<NORMAL_THRESHOLD){
		P3[i].nx_c=0;
		P3[i].ny_c=0;
		P3[i].nmag_c=1e-20;
	}

	// KERNEL_clc_normal_gradient2D ---------------
	P3[i].nx=tmpnx;
	P3[i].ny=tmpny;
	Real ntmpnmg=sqrt(tmpnx*tmpnx+tmpny*tmpny);
	P3[i].nmag=ntmpnmg;
	if(ntmpnmg<NORMAL_THRESHOLD){
		P3[i].nx=0;
		P3[i].ny=0;
		P3[i].nmag=1e-20;
	}
	//---------------------------------------------
}
////////////////////////////////////////////////////////////////////////
// calcuate normal gradient vector for two-phase flow surface tension model (2017.04.20 jyb)
__global__ void KERNEL_clc_normal_gradient_c3D(int_t inout,int_t*g_str,int_t*g_end,part1*P1,part3*P3)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type!=inout) return;

	int_t ptypei;
	int_t icell,jcell,kcell;
	Real xi,yi,zi;
	Real cci,mi,rhoi;
	Real tmpx,tmpy,tmpz;
	Real tmpnx,tmpny,tmpnz;
	Real search_range,tmp_h,tmp_A;

	ptypei=P1[i].p_type;

	// KERNEL_clc_normal_gradient3D ---------------
	mi=P1[i].m;
	rhoi=P1[i].rho;
	//---------------------------------------------

	xi=P1[i].x;
	yi=P1[i].y;
	zi=P1[i].z;
	cci=P3[i].cc;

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

	tmpx=tmpy=tmpz=0.0;
	tmpnx=tmpny=tmpnz=0.0;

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
						if(tdist>0&&tdist<search_range){
							Real tdwij,mj,rhoj,ccj,C_s;
							tdwij=calc_kernel_dwij(tmp_A,tmp_h,tdist);

							mj=P1[j].m;
							rhoj=P1[j].rho;
							ccj=P3[j].cc;

							C_s=(mj/rhoj)*(ccj-cci)*(ptypei==P1[j].p_type)*tdwij/tdist;
							tmpx+=C_s*(xj-xi);
							tmpy+=C_s*(yj-yi);
							tmpz+=C_s*(zj-zi);


							// KERNEL_clc_normal_gradient3D ---------------
							Real nC_s,nC_sx,nC_sy,nC_sz,nC_st;
							nC_s=(ptypei!=P1[j].p_type);

							nC_st=nC_s*((mi/rhoi)*(mi/rhoi)+(mj/rhoj)*(mj/rhoj));
							nC_st*=(rhoi/(rhoi+rhoj))*(rhoi/mi)*tdwij;

							nC_sx=nC_st*(xj-xi)/tdist;
							nC_sy=nC_st*(yj-yi)/tdist;
							nC_sz=nC_st*(zj-zi)/tdist;

							tmpnx+=nC_sx;
							tmpny+=nC_sy;
							tmpnz+=nC_sz;
							//---------------------------------------------
						}
					}
				}
			}
		}
	}
	P3[i].nx_c=tmpx;
	P3[i].ny_c=tmpy;
	P3[i].nz_c=tmpz;
	Real tmpnmg=sqrt(tmpx*tmpx+tmpy*tmpy+tmpz*tmpz);
	P3[i].nmag_c=tmpnmg;
	if(tmpnmg<NORMAL_THRESHOLD){
		P3[i].nx_c=0;
		P3[i].ny_c=0;
		P3[i].nz_c=0;
		P3[i].nmag_c=1e-20;
	}

	// KERNEL_clc_normal_gradient3D ---------------
	P3[i].nx=tmpnx;
	P3[i].ny=tmpny;
	P3[i].nz=tmpnz;
	Real ntmpnmg=sqrt(tmpnx*tmpnx+tmpny*tmpny+tmpnz*tmpnz);
	P3[i].nmag=ntmpnmg;
	if(ntmpnmg<NORMAL_THRESHOLD){
		P3[i].nx=0;
		P3[i].ny=0;
		P3[i].nz=0;
		P3[i].nmag=1e-20;
	}
	//---------------------------------------------
}
////////////////////////////////////////////////////////////////////////
__global__ void KERNEL_add_surface_tension2D(int_t inout,int_t*g_str,int_t*g_end,part1*P1,part2*P2,part3*P3)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type!=inout) return;

	int_t ptypei;
	int_t icell,jcell;

	Real xi,yi;
	Real sigmai,rhoi,hi,tempi;
	Real nxi,nyi,nmagi;
	Real nx_ci,ny_ci,nmag_ci,curvi;
	Real search_range,tmp_A;
	Real tmpn,tmpd;

	hi=P1[i].h;
	tmp_A=calc_tmpA(hi);
	search_range=k_search_kappa*hi;

	ptypei=P1[i].p_type;

	xi=P1[i].x;
	yi=P1[i].y;
	tempi=P1[i].temp;
	rhoi=P1[i].rho;
	nxi=P3[i].nx;
	nyi=P3[i].ny;
	nmagi=P3[i].nmag;
	nx_ci=P3[i].nx_c;
	ny_ci=P3[i].ny_c;
	nmag_ci=P3[i].nmag_c;

	sigmai=sigma(tempi,ptypei);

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

			if(k<0||k>=k_num_cells-1) continue;
			if(g_str[k]!=cu_memset){
				int_t fend=g_end[k];
				for(int_t j=g_str[k];j<fend;j++){
					Real xj,yj,tdist;
					xj=P1[j].x;
					yj=P1[j].y;

					tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj));
					if(tdist>0&&tdist<search_range){
						int_t ptypej;
						Real tdwij,mj,rhoj,nx_cj,ny_cj,nmag_cj,Phi_s,tmpnt;
						tdwij=calc_kernel_dwij(tmp_A,hi,tdist);

						ptypej=P1[j].p_type;
						mj=P1[j].m;
						rhoj=P1[j].rho;
						nx_cj=P3[j].nx_c;
						ny_cj=P3[j].ny_c;
						nmag_cj=P3[j].nmag_c;
						Phi_s=-(ptypei!= ptypej)+(ptypei==ptypej);

						//tmpnt=k_dim*(mj/rhoj)*(((nx_ci/nmag_ci)-Phi_s*(nx_cj/nmag_cj))*(xj-xi)+((ny_ci/nmag_ci)
						//			-Phi_s*(ny_cj/nmag_cj))*(yj-yi))*tdwij/tdist;

						tmpnt=((nx_ci/nmag_ci)-Phi_s*(nx_cj/nmag_cj))*(xj-xi);
						tmpnt+=((ny_ci/nmag_ci)-Phi_s*(ny_cj/nmag_cj))*(yj-yi);
						tmpnt*=k_dim*(mj/rhoj)*tdwij/tdist;
						tmpn+=tmpnt;
						tmpd+=(mj/rhoj)*tdist*abs(tdwij);
					}
				}
			}
		}
	}
	if((nmagi>0.1/hi)&(tmpn>0)) curvi=tmpn/tmpd;
	else curvi=0;

	P3[i].ftotalx+=sigmai*curvi*nxi/rhoi;
	P3[i].ftotaly+=sigmai*curvi*nyi/rhoi;
}
////////////////////////////////////////////////////////////////////////
__global__ void KERNEL_add_surface_tension3D(int_t inout,int_t*g_str,int_t*g_end,part1*P1,part2*P2,part3*P3)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type!=inout) return;

	int_t ptypei,ptypej;
	int_t icell,jcell,kcell;

	Real xi,yi,zi;
	Real sigmai,rhoi,hi,tempi;
	Real nxi,nyi,nzi,nmagi;
	Real nx_ci,ny_ci,nz_ci,nmag_ci,curvi;
	Real search_range,tmp_A;
	Real tmpn,tmpd;

	hi=P1[i].h;
	tmp_A=calc_tmpA(hi);
	search_range=k_search_kappa*hi;

	ptypei=P1[i].p_type;
	tempi=P1[i].temp;
	rhoi=P1[i].rho;
	xi=P1[i].x;
	yi=P1[i].y;
	zi=P1[i].z;
	nxi=P3[i].nx;
	nyi=P3[i].ny;
	nzi=P3[i].nz;
	nmagi=P3[i].nmag;
	nx_ci=P3[i].nx_c;
	ny_ci=P3[i].ny_c;
	nz_ci=P3[i].nz_c;
	nmag_ci=P3[i].nmag_c;

	sigmai=sigma(tempi,ptypei);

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

				if(k<0||k>=k_num_cells-1) continue;
				if(g_str[k]!=cu_memset){
					int_t fend=g_end[k];
					for(int_t j=g_str[k];j<fend;j++){
						Real xj,yj,zj,tdist;
						xj=P1[j].x;
						yj=P1[j].y;
						zj=P1[j].z;

						tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj)+(zi-zj)*(zi-zj));
						if(tdist>0&&tdist<search_range){
							Real tdwij,mj,rhoj,nx_cj,ny_cj,nz_cj,nmag_cj,Phi_s,tmpnt;
							tdwij=calc_kernel_dwij(tmp_A,hi,tdist);

							ptypej=P1[j].p_type;
							mj=P1[j].m;
							rhoj=P1[j].rho;
							nx_cj=P3[j].nx_c;
							ny_cj=P3[j].ny_c;
							nz_cj=P3[j].nz_c;
							nmag_cj=P3[j].nmag_c;

							Phi_s=-(ptypei!= ptypej)+(ptypei==ptypej);

							//tmpnt=k_dim*(mj/rhoj)*(((nx_ci/nmag_ci)-Phi_s*(nx_cj/nmag_cj))*(xj-xi)+((ny_ci/nmag_ci)
							//			-Phi_s*(ny_cj/nmag_cj))*(yj-yi)+((nz_ci/nmag_ci)-Phi_s*(nz_cj/nmag_cj))*(zj-zi))*tdwij/tdist;

							tmpnt=((nx_ci/nmag_ci)-Phi_s*(nx_cj/nmag_cj))*(xj-xi);
							tmpnt+=((ny_ci/nmag_ci)-Phi_s*(ny_cj/nmag_cj))*(yj-yi);
							tmpnt+=((nz_ci/nmag_ci)-Phi_s*(nz_cj/nmag_cj))*(zj-zi);
							tmpnt*=k_dim*(mj/rhoj)*tdwij/tdist;

							tmpn+=tmpnt;
							tmpd+=(mj/rhoj)*tdist*abs(tdwij);
						}
					}
				}
			}
		}
	}
	if ((nmagi>0.1/hi)&(tmpn>0)) curvi=tmpn/tmpd;
	else curvi=0;

	P3[i].ftotalx+=sigmai*curvi*nxi/rhoi;
	P3[i].ftotaly+=sigmai*curvi*nyi/rhoi;
	P3[i].ftotalz+=sigmai*curvi*nzi/rhoi;
}
////////////////////////////////////////////////////////////////////////
__global__ void KERNEL_interaction2D(int_t inout,int_t*g_str,int_t*g_end,part1*P1,part2*P2,part3*P3, part1*TP1)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type!=inout) return;

	int_t ptypei, buffer_type_i;
	int_t icell,jcell;
	Real xi,yi,uxi,uyi,kci,eta;
	Real pi,hi,mi,mi8,mri,rhoi,tempi,visi,betai;
	Real diffi,concni;
	Real nxi,nyi,nmagi,sigmai;			// for surface tension
	Real nx_ci,ny_ci,nmag_ci,curvi; 	// for surface tension
	Real search_range,tmp_A,tmp_Rc,tmp_Rd;
	Real tmpx,tmpy,tmpn,tmpd;
	Real tmp_fsn, tmp_fsd;
	Real tmpx_, tmpy_;
	
	ptypei=P1[i].p_type;
	buffer_type_i=P1[i].buffer_type;

	xi=P1[i].x;
	yi=P1[i].y;
	uxi=P1[i].ux;
	uyi=P1[i].uy;
	hi=P1[i].h;
	tempi=P1[i].temp;
	pi=P1[i].pres;
	mi=P1[i].m;
	rhoi=P1[i].rho;

	tmp_A=calc_tmpA(hi);
	search_range=k_search_kappa*hi;	// search range
	mi8=0.08/mi;
	mri=(mi/rhoi);


	visi=viscosity(tempi,ptypei)+P3[i].vis_t;
	betai=thermal_expansion(tempi,ptypei);

	if(k_fs_solve){

		nxi=P3[i].nx;
		nyi=P3[i].ny;
		nmagi=P3[i].nmag;
		nx_ci=P3[i].nx_c;
		ny_ci=P3[i].ny_c;
		nmag_ci=P3[i].nmag_c;

		sigmai=sigma(tempi,ptypei);
	}

	if(k_con_solve){
		kci=conductivity(tempi,ptypei);
		eta=0.001*hi;
	}

	if(k_concn_solve){
		concni=P1[i].concn;
		diffi=diffusion_coefficient(tempi,ptypei);
	}


	// calculate I,J,K in cell
	if((k_x_max==k_x_min)){icell=0;}
	else{icell=min(floor((xi-k_x_min)/(k_x_max-k_x_min)*k_NI),k_NI-1);}
	if((k_y_max==k_y_min)){jcell=0;}
	else{jcell=min(floor((yi-k_y_min)/(k_y_max-k_y_min)*k_NJ),k_NJ-1);}
	// out-of-range handling
	if(icell<0) icell=0;	if(jcell<0) jcell=0;

	tmpx=tmpy=0.0;
	tmpx_=tmpy_=0.0;
	tmpn=0.0;
	tmpd=1.0;
	tmp_Rc=0.0;
	tmp_Rd=0.0;
	tmp_fsn=0.0;
	tmp_fsd=0.0;

	for(int_t y=-1;y<=1;y++){
		for(int_t x=-1;x<=1;x++){
			// int_t k=(icell+x)+k_NI*(jcell+y);
			int_t k=idx_cell(icell+x,jcell+y,0);

			if(((icell+x)<0)||((icell+x)>(k_NI-1))||((jcell+y)<0)||((jcell+y)>(k_NJ-1))) continue;
			if(g_str[k]!=cu_memset){
				int_t fend=g_end[k];
				for(int_t j=g_str[k];j<fend;j++){
					Real xj,yj,tdist; //rr
					xj=P1[j].x;
					yj=P1[j].y;

					tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj))+1e-20;
					if(tdist<search_range){
						int_t ptypej, buffer_type_j;
						Real tdwx,tdwy,uxj,uyj,mj,tempj,rhoj,pj,hj,kcj,sum_con_H, diffj, concnj,tmprd;
						Real nx_cj,ny_cj,nmag_cj,Phi_s,tmpnt;	// for surface tension

						Real twij=calc_kernel_wij(tmp_A,hi,tdist);
						Real tdwij=calc_kernel_dwij(tmp_A,hi,tdist);

						tdwx=tdwij*(xi-xj)/tdist;
						tdwy=tdwij*(yi-yj)/tdist;


						if(k_kgc_solve>0){
							apply_gradient_correction_2D(P3[i].Cm,twij,tdwx,tdwy,&tdwx,&tdwy);
						}

						ptypej=P1[j].p_type;
						uxj=P1[j].ux;
						uyj=P1[j].uy;
						mj=P1[j].m;
						tempj=P1[j].temp;
						rhoj=P1[j].rho;
						pj=P1[j].pres;
						hj=P1[j].h;
						buffer_type_j=P1[j].buffer_type;


						if(k_fp_solve){
							Real C_p=-mj*(pi+pj)/(rhoi*rhoj);
							tmpx+=C_p*tdwx;
							tmpy+=C_p*tdwy;

							tmpx_+=C_p*tdwx*(ptypej==1 && (ptypei==0&&buffer_type_i==0));
							tmpy_+=C_p*tdwy*(ptypej==1 && (ptypei==0&&buffer_type_i==0));

						}
						if(k_fv_solve){
							Real visj,C_v;
							visj=viscosity(tempj,ptypej)+P3[j].vis_t;
							
							//if (buffer_type_j>2) visj=0.0; 
							
							C_v=(xi-xj)*tdwx+(yi-yj)*tdwy;
							C_v*=4*(mj/(rhoi*rhoj));
							C_v*=(visi*visj)/(visi+visj);
							C_v/=tdist;
							C_v/=tdist;

							tmpx+=C_v*(uxi-uxj);
							tmpy+=C_v*(uyi-uyj);

							tmpx_+=C_v*(uxi-uxj)*(ptypej==1 && (ptypei==0&&buffer_type_i==0));
							tmpy_+=C_v*(uyi-uyj)*(ptypej==1 && (ptypei==0&&buffer_type_i==0));
						}
						if(k_fva_solve){
							Real uij_xij=(uxi-uxj)*(xi-xj)+(uyi-uyj)*(yi-yj);
							if(uij_xij<0){
								Real h_ij,phi_ij,P_ij;
								h_ij=(hi+hj)*0.5;
								phi_ij=h_ij*uij_xij;
								phi_ij/=(tdist*tdist+0.01*h_ij*h_ij);
								P_ij=mi*phi_ij*(-Alpha*k_soundspeed+Beta*phi_ij);
								P_ij/=(rhoi+rhoj);
								P_ij*=0.5;
								//P_ij=mi*(-Alpha*k_soundspeed*phi_ij+Beta*phi_ij*phi_ij)/(rhoi+rhoj)*0.5;
								tmpx+=-(P_ij)*tdwx;
								tmpy+=-(P_ij)*tdwy;
							}
						}
						if(k_interface_solve){
							int_t flag;
							Real mrj,C_i;
							flag=(ptypei!=BOUNDARY)&&(ptypei!=MOVING)&&(ptypej!=BOUNDARY)&&(ptypej!=MOVING)&&(ptypei!=ptypej);
							mrj=mj/rhoj;
							C_i=abs(pi)*mri*mri+abs(pj)*mrj*mrj*(flag);
							C_i*=mi8*tdwij/tdist;
							//C_i=0.08/mi*(abs(pi)*(mi/rhoi)*(mi/rhoi)+abs(pj)*(mj/rhoj)*(mj/rhoj)*((ptypei!= BOUNDARY)&&(ptypei!=MOVING)&&(ptypej!=BOUNDARY)&&(ptypej!=MOVING)&&(ptypei!=ptypej)))*tdwij/tdist;
							// apply interface sharpness force just for the fluid particles (2017.06.22 jyb)
							tmpx+=C_i*(xj-xi);
							tmpy+=C_i*(yj-yi);

						}
						if(k_fb_solve){
							if((ptypei==FLUID)&(ptypej!=FLUID)){
								Real fb_ij=k_c_repulsive/(tdist+1e-10)/(tdist+1e-10)*twij*(2*mj/(mi+mj));
								tmpx+=fb_ij*(xi-xj);
								tmpy+=fb_ij*(yi-yj);
							}
						}
						if(k_fs_solve){

							nx_cj=P3[j].nx_c;
							ny_cj=P3[j].ny_c;

							nmag_cj=P3[j].nmag_c;
							Phi_s=-(ptypei!= ptypej)+(ptypei==ptypej);

							tmpnt=((nx_ci/nmag_ci)-Phi_s*(nx_cj/nmag_cj))*(xj-xi);
							tmpnt+=((ny_ci/nmag_ci)-Phi_s*(ny_cj/nmag_cj))*(yj-yi);

							tmpnt*=k_dim*(mj/rhoj)*tdwij/tdist;
							tmp_fsn+=tmpnt;
							tmp_fsd+=(mj/rhoj)*tdist*abs(tdwij);

						}
						if(k_boussinesq_solve){
							if((ptypei!=BOUNDARY)&(ptypei!=MOVING)){
								tmpn+=mj*(tempj-tempi)*twij*(ptypei==ptypej)/rhoj;
								tmpd+=mj*twij*(ptypei==ptypej)/rhoj;
							}
						}
						if(k_con_solve){
								kcj=conductivity(tempj, ptypej);
								sum_con_H=4.0*mj*kcj*kci*(tempi-tempj)*tdwij;
								sum_con_H/=(tdist+eta*eta)*rhoi*rhoj*(kci+kcj);
								tmp_Rc+=sum_con_H;
						}
						if(k_concn_solve){
							concnj=P1[j].concn;
							diffj=diffusion_coefficient(tempj,ptypej);
							tmprd=mi*(diffi*rhoi+diffj*rhoj);
							tmprd*=((xi-xj)*tdwx+(yi-yj)*tdwy);
							tmprd/=(rhoi*rhoj*(tdist*tdist+0.01*hi*hi));
							tmprd*=(concni-concnj)*(ptypei==ptypej);

							tmp_Rd+=tmprd;
						}
					}
				}
			}
		}
	}
	// y-directional gravitational force
	// if(k_fg_solve) tmpy+=-Gravitational_CONST;
	if(k_fg_solve) tmpy+=+0.05*Gravitational_CONST;
	if(k_boussinesq_solve) tmpy+=-betai*Gravitational_CONST*(tmpn/tmpd);
	if(k_fs_solve){
		if((nmagi>0.1/hi)&(tmp_fsn>0)) curvi=tmp_fsn/tmp_fsd;
		else curvi=0;

		tmpx+=sigmai*curvi*nxi/rhoi;
		tmpy+=sigmai*curvi*nyi/rhoi;
	}

	P3[i].ftotalx=tmpx;
	P3[i].ftotaly=tmpy+1.960e-4;
	
	TP1[i].fx_cylinder=tmpx_;
	TP1[i].fy_cylinder=tmpy_;


	P3[i].ftotal=sqrt(tmpx*tmpx+tmpy*tmpy);

	if(k_con_solve) P3[i].denthalpy=tmp_Rc;
	if(k_concn_solve)	P3[i].dconcn=tmp_Rd;


}
////////////////////////////////////////////////////////////////////////
__global__ void KERNEL_interaction3D(int_t inout,int_t*g_str,int_t*g_end,part1*P1,part2*P2,part3*P3)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].i_type!=inout) return;

	int_t ptypei;
	int_t icell,jcell,kcell;
	Real xi,yi,zi,uxi,uyi,uzi,kci,eta;
	Real pi,hi,mi,mi8,mri,rhoi,tempi,visi,betai;
	Real diffi,concni;
	Real nxi,nyi,nzi,nmagi,sigmai;			// for surface tension
	Real nx_ci,ny_ci,nz_ci,nmag_ci,curvi; 	// for surface tension
	Real search_range,tmp_A,tmp_Rc,tmp_Rd;
	Real tmpx,tmpy,tmpz,tmpn,tmpd;
	Real tmp_fsn, tmp_fsd;

	ptypei=P1[i].p_type;

	xi=P1[i].x;
	yi=P1[i].y;
	zi=P1[i].z;
	uxi=P1[i].ux;
	uyi=P1[i].uy;
	uzi=P1[i].uz;
	hi=P1[i].h;
	tempi=P1[i].temp;
	pi=P1[i].pres;
	mi=P1[i].m;
	rhoi=P1[i].rho;

	tmp_A=calc_tmpA(hi);
	search_range=k_search_kappa*hi;	// search range

	if(k_fs_solve){

		nxi=P3[i].nx;
		nyi=P3[i].ny;
		nzi=P3[i].nz;

		nmagi=P3[i].nmag;
		nx_ci=P3[i].nx_c;
		ny_ci=P3[i].ny_c;
		nz_ci=P3[i].nz_c;

		nmag_ci=P3[i].nmag_c;

		sigmai=sigma(tempi,ptypei);
	}

	if(k_con_solve){
		eta=0.001*hi;
		kci=conductivity(tempi,ptypei);
	}
	if(k_concn_solve){
		concni=P1[i].concn;
		diffi=diffusion_coefficient(tempi,ptypei);
	}

	mi8=0.08/mi; // .. interface force
	mri=(mi/rhoi);

	visi=viscosity(tempi,ptypei)+P3[i].vis_t;
	betai=thermal_expansion(tempi,ptypei);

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
	tmpn=0.0;
	tmpd=1.0;
	tmp_Rc=0.0;
	tmp_Rd=0.0;
	tmp_fsn=0.0;
	tmp_fsd=0.0;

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
							int_t ptypej;
							Real tdwx,tdwy,tdwz,uxj,uyj,uzj,mj,tempj,rhoj,pj,hj,kcj,sum_con_H,diffj,concnj,tmprd;
							Real nx_cj,ny_cj,nz_cj,nmag_cj,Phi_s,tmpnt;	// for surface tension

							Real twij=calc_kernel_wij(tmp_A,hi,tdist);
							Real tdwij=calc_kernel_dwij(tmp_A,hi,tdist);

							tdwx=tdwij*(xi-xj)/tdist;
							tdwy=tdwij*(yi-yj)/tdist;
							tdwz=tdwij*(zi-zj)/tdist;


							if(k_kgc_solve>0){
								apply_gradient_correction_3D(P3[i].Cm,twij,tdwx,tdwy,tdwz,&tdwx,&tdwy,&tdwz);
							}

							ptypej=P1[j].p_type;
							uxj=P1[j].ux;
							uyj=P1[j].uy;
							uzj=P1[j].uz;
							mj=P1[j].m;
							tempj=P1[j].temp;
							rhoj=P1[j].rho;
							pj=P1[j].pres;
							hj=P1[j].h;


							if(k_fp_solve){
								Real C_p=-mj*(pi+pj)/(rhoi*rhoj);
								tmpx+=C_p*tdwx;
								tmpy+=C_p*tdwy;
								tmpz+=C_p*tdwz;
							}
							if(k_fv_solve){
								Real visj,C_v;
								visj=viscosity(tempj,ptypej)+P3[j].vis_t;
								//C_v=4*(mj/(rhoi*rhoj))*((visi*visj)/(visi+visj))*((xi-xj)*tdwx+(yi-yj)*tdwy+(zi-zj)*tdwz)/tdist/tdist;
								C_v=(xi-xj)*tdwx+(yi-yj)*tdwy+(zi-zj)*tdwz;
								C_v*=(visi*visj)/(visi+visj);
								C_v*=4*(mj/(rhoi*rhoj));
								C_v/=tdist;
								C_v/=tdist;

								tmpx+=C_v*(uxi-uxj);
								tmpy+=C_v*(uyi-uyj);
								tmpz+=C_v*(uzi-uzj);
							}

							if(k_fva_solve){
								Real uij_xij=(uxi-uxj)*(xi-xj)+(uyi-uyj)*(yi-yj)+(uzi-uzj)*(zi-zj);
								if(uij_xij<0){
									Real h_ij,phi_ij,P_ij;
									//
									h_ij=(hi+hj)*0.5;
									phi_ij=h_ij*uij_xij;
									phi_ij/=(tdist*tdist+0.01*h_ij*h_ij);
									P_ij=mi*phi_ij*(-Alpha*k_soundspeed+Beta*phi_ij);
									P_ij/=(rhoi+rhoj);
									P_ij*=0.5;
									//P_ij=mi*(-Alpha*k_soundspeed*phi_ij+Beta*phi_ij*phi_ij)/(rhoi+rhoj)*0.5;
									tmpx+=-(P_ij)*tdwx;
									tmpy+=-(P_ij)*tdwy;
									tmpz+=-(P_ij)*tdwz;
								}
							}

							if(k_interface_solve){
								int_t flag;
								Real mrj,C_i;
								//
								flag=(ptypei!=BOUNDARY)&&(ptypei!=MOVING)&&(ptypej!=BOUNDARY)&&(ptypej!=MOVING)&&(ptypei!=ptypej);
								mrj=mj/rhoj;
								C_i=abs(pi)*mri*mri+abs(pj)*mrj*mrj*(flag);
								C_i*=mi8*tdwij/tdist;

								//C_i=0.08/mi*(abs(pi)*(mi/rhoi)*(mi/rhoi)+abs(pj)*(mj/rhoj)*(mj/rhoj)*((ptypei!= BOUNDARY)&&(ptypei!=MOVING)&&(ptypej!=BOUNDARY)&&(ptypej!=MOVING)&&(ptypei!=ptypej)))*tdwij/tdist;
								// apply interface sharpness force just for the fluid particles (2017.06.22 jyb)
								tmpx+=C_i*(xj-xi);
								tmpy+=C_i*(yj-yi);
								tmpz+=C_i*(zj-zi);
							}
							if(k_fb_solve){
								if((ptypei==FLUID)&(ptypej!=FLUID)){
									Real fb_ij=k_c_repulsive/(tdist+1e-10)/(tdist+1e-10)*twij*(2*mj/(mi+mj));

									tmpx+=fb_ij*(xi-xj);
									tmpy+=fb_ij*(yi-yj);
									tmpz+=fb_ij*(zi-zj);
								}
							}
							if(k_fs_solve){

								nx_cj=P3[j].nx_c;
								ny_cj=P3[j].ny_c;
								nz_cj=P3[j].nz_c;

								nmag_cj=P3[j].nmag_c;
								Phi_s=-(ptypei!= ptypej)+(ptypei==ptypej);

								tmpnt=((nx_ci/nmag_ci)-Phi_s*(nx_cj/nmag_cj))*(xj-xi);
								tmpnt+=((ny_ci/nmag_ci)-Phi_s*(ny_cj/nmag_cj))*(yj-yi);
								tmpnt+=((nz_ci/nmag_ci)-Phi_s*(nz_cj/nmag_cj))*(zj-zi);

								tmpnt*=k_dim*(mj/rhoj)*tdwij/tdist;
								tmp_fsn+=tmpnt;
								tmp_fsd+=(mj/rhoj)*tdist*abs(tdwij);
							}
							if(k_boussinesq_solve){
								if((ptypei!=BOUNDARY)&(ptypei!=MOVING)){
									tmpn+=mj*(tempj-tempi)*twij*(ptypei==ptypej)/rhoj;
									tmpd+=mj*twij*(ptypei==ptypej)/rhoj;
								}
							}
							if(k_con_solve){
									kcj=conductivity(tempj, ptypej);
									sum_con_H=4.0*mj*kcj*kci*(tempi-tempj)*tdwij;
									sum_con_H/=(tdist+eta*eta)*rhoi*rhoj*(kci+kcj);
									tmp_Rc+=sum_con_H;
							}
							if(k_concn_solve){
								concnj=P1[j].concn;
								diffj=diffusion_coefficient(tempj,ptypej);
								tmprd=mi*(diffi*rhoi+diffj*rhoj);
								tmprd*=((xi-xj)*tdwx+(yi-yj)*tdwy+(zi-zj)*tdwz);
								tmprd/=(rhoi*rhoj*(tdist*tdist+0.01*hi*hi));
								tmprd*=(concni-concnj)*(ptypei==ptypej);

								tmp_Rd+=tmprd;
							}
						}
					}
				}
			}
		}
	}
	// z-directional gravitational force
	if(k_fg_solve) tmpz+=-Gravitational_CONST;
	if(k_boussinesq_solve) tmpz+=-betai*Gravitational_CONST*(tmpn/tmpd);
	if(k_fs_solve){
		if((nmagi>0.1/hi)&(tmp_fsn>0)) curvi=tmp_fsn/tmp_fsd;
		else curvi=0;

		tmpx+=sigmai*curvi*nxi/rhoi;
		tmpy+=sigmai*curvi*nyi/rhoi;
		tmpz+=sigmai*curvi*nzi/rhoi;
	}

	P3[i].ftotalx=tmpx;
	P3[i].ftotaly=tmpy;
	P3[i].ftotalz=tmpz;

	P3[i].ftotal=sqrt(tmpx*tmpx+tmpy*tmpy+tmpz*tmpz);

	if(k_con_solve)	P3[i].denthalpy=tmp_Rc;
	if(k_concn_solve) P3[i].dconcn=tmp_Rd;
}

// ////////////////////////////////////////////////////////////////////////
// __global__ void KERNEL_clc_ftotal(int_t inout,part1*P1,part3*P3)
// {
// 	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
// 	if(i>=k_num_part2) return;
// 	if(P1[i].i_type!=inout) return;
//
// 	Real tmpx,tmpy,tmpz;
// 	tmpx=P3[i].ftotalx;
// 	tmpy=P3[i].ftotaly;
// 	tmpz=P3[i].ftotalz;
//
// 	P3[i].ftotal=sqrt(tmpx*tmpx+tmpy*tmpy+tmpz*tmpz);
// }
////////////////////////////////////////////////////////////////////////
// void calculate_force(int_t inout,int_t*g_str,int_t*g_end,part1*P1,part2*P2,part3*P3){
// 	dim3 b,t;
// 	t.x=128;
// 	b.x=(num_part-1)/t.x+1;

// 	if(dim==2){
// 		if(turbulence_model==Laminar) coco_viscous_force2D<<<b,t>>>(inout,g_str,g_end,P1,P2,P3);
// 		else if(turbulence_model==K_LM) coco_turbulence_viscous_force2D<<<b,t>>>(inout,g_str,g_end,P1,P2,P3);
// 		else if(turbulence_model==K_E) coco_turbulence_viscous_force2D<<<b,t>>>(inout,g_str,g_end,P1,P2,P3);
// 		else if(turbulence_model==SPS) coco_SPS_viscous_force2D<<<b,t>>>(inout,g_str,g_end,P1,P2,P3);
// 		else if(turbulence_model==HB) coco_HB_viscous_force2D<<<b,t>>>(inout,g_str,g_end,P1,P2,P3);
// 		else coco_viscous_force2D<<<b,t>>>(inout,g_str,g_end,P1,P2,P3);
// 		cudaDeviceSynchronize();

// 		if(fs_solve==1){
// 			// surface tension force calculation function (2017.04.20 jyb)
// 			KERNEL_clc_color_field2D<<<b,t>>>(g_str,g_end,P1,P3);
// 			cudaDeviceSynchronize();
// 			// KERNEL_clc_normal_gradient_c include KERNEL_clc_normal_gradient
// 			KERNEL_clc_normal_gradient_c2D<<<b,t>>>(inout,g_str,g_end,P1,P3);
// 			cudaDeviceSynchronize();
// 			KERNEL_add_surface_tension2D<<<b,t>>>(inout,g_str,g_end,P1,P2,P3);
// 			cudaDeviceSynchronize();
// 		}
// 	}
// 	if(dim==3){
// 		if(turbulence_model==Laminar) coco_viscous_force3D<<<b,t>>>(inout,g_str,g_end,P1,P2,P3);
// 		else if(turbulence_model==K_LM) coco_turbulence_viscous_force3D<<<b,t>>>(inout,g_str,g_end,P1,P2,P3);
// 		else if(turbulence_model==K_E) coco_turbulence_viscous_force3D<<<b,t>>>(inout,g_str,g_end,P1,P2,P3);
// 		else if(turbulence_model==SPS) coco_SPS_viscous_force3D<<<b,t>>>(inout,g_str,g_end,P1,P2,P3);
// 		else if(turbulence_model==HB) coco_HB_viscous_force3D<<<b,t>>>(inout,g_str,g_end,P1,P2,P3);
// 		else coco_viscous_force3D<<<b,t>>>(inout,g_str,g_end,P1,P2,P3);
// 		cudaDeviceSynchronize();

// 		if(fs_solve==1){
// 			// surface tension force calculation function (2017.04.20 jyb)
// 			KERNEL_clc_color_field3D<<<b,t>>>(g_str,g_end,P1,P3);
// 			cudaDeviceSynchronize();
// 			// KERNEL_clc_normal_gradient_c include KERNEL_clc_normal_gradient
// 			KERNEL_clc_normal_gradient_c3D<<<b,t>>>(inout,g_str,g_end,P1,P3);
// 			cudaDeviceSynchronize();
// 			KERNEL_add_surface_tension3D<<<b,t>>>(inout,g_str,g_end,P1,P2,P3);
// 			cudaDeviceSynchronize();
// 		}
// 	}
// 	// sum up forces
// 	KERNEL_clc_ftotal<<<b,t>>>(inout,P1,P3);
// 	cudaDeviceSynchronize();
// }
////////////////////////////////////////////////////////////////////////
// void calculate_force_stream(int_t inout,int_t*g_str,int_t*g_end,part1*P1,part2*P2,part3*P3,int_t tid){
// 	dim3 b,t;
// 	t.x=128;
// 	b.x=(num_part-1)/t.x+1;

// 	if(dim==2){
// 		if(turbulence_model==Laminar) coco_viscous_force2D<<<b,t,0,str1[tid]>>>(inout,g_str,g_end,P1,P2,P3);
// 		else if(turbulence_model==K_LM) coco_turbulence_viscous_force2D<<<b,t,0,str1[tid]>>>(inout,g_str,g_end,P1,P2,P3);
// 		else if(turbulence_model==K_E) coco_turbulence_viscous_force2D<<<b,t,0,str1[tid]>>>(inout,g_str,g_end,P1,P2,P3);
// 		else if(turbulence_model==SPS) coco_SPS_viscous_force2D<<<b,t,0,str1[tid]>>>(inout,g_str,g_end,P1,P2,P3);
// 		else if(turbulence_model==HB) coco_HB_viscous_force2D<<<b,t,0,str1[tid]>>>(inout,g_str,g_end,P1,P2,P3);
// 		else coco_viscous_force2D<<<b,t,0,str1[tid]>>>(inout,g_str,g_end,P1,P2,P3);
// 		cudaDeviceSynchronize();

// 		if(fs_solve==1){
// 			// surface tension force calculation function (2017.04.20 jyb)
// 			KERNEL_clc_color_field2D<<<b,t,0,str1[tid]>>>(g_str,g_end,P1,P3);
// 			cudaDeviceSynchronize();
// 			// KERNEL_clc_normal_gradient_c include KERNEL_clc_normal_gradient
// 			KERNEL_clc_normal_gradient_c2D<<<b,t,0,str1[tid]>>>(inout,g_str,g_end,P1,P3);
// 			cudaDeviceSynchronize();
// 			KERNEL_add_surface_tension2D<<<b,t,0,str1[tid]>>>(inout,g_str,g_end,P1,P2,P3);
// 			cudaDeviceSynchronize();
// 		}
// 	}
// 	if(dim==3){
// 		if(turbulence_model==Laminar) coco_viscous_force3D<<<b,t,0,str1[tid]>>>(inout,g_str,g_end,P1,P2,P3);
// 		else if(turbulence_model==K_LM) coco_turbulence_viscous_force3D<<<b,t,0,str1[tid]>>>(inout,g_str,g_end,P1,P2,P3);
// 		else if(turbulence_model==K_E) coco_turbulence_viscous_force3D<<<b,t,0,str1[tid]>>>(inout,g_str,g_end,P1,P2,P3);
// 		else if(turbulence_model==SPS) coco_SPS_viscous_force3D<<<b,t,0,str1[tid]>>>(inout,g_str,g_end,P1,P2,P3);
// 		else if(turbulence_model==HB) coco_HB_viscous_force3D<<<b,t,0,str1[tid]>>>(inout,g_str,g_end,P1,P2,P3);
// 		else coco_viscous_force3D<<<b,t,0,str1[tid]>>>(inout,g_str,g_end,P1,P2,P3);
// 		cudaDeviceSynchronize();

// 		if(fs_solve==1){
// 			// surface tension force calculation function (2017.04.20 jyb)
// 			KERNEL_clc_color_field3D<<<b,t,0,str1[tid]>>>(g_str,g_end,P1,P3);
// 			cudaDeviceSynchronize();
// 			// KERNEL_clc_normal_gradient_c include KERNEL_clc_normal_gradient
// 			KERNEL_clc_normal_gradient_c3D<<<b,t,0,str1[tid]>>>(inout,g_str,g_end,P1,P3);
// 			cudaDeviceSynchronize();
// 			KERNEL_add_surface_tension3D<<<b,t,0,str1[tid]>>>(inout,g_str,g_end,P1,P2,P3);
// 			cudaDeviceSynchronize();
// 		}
// 	}
// 	// sum up forces
// 	KERNEL_clc_ftotal<<<b,t,0,str1[tid]>>>(inout,P1,P3);
// 	cudaDeviceSynchronize();
// }

////////////////////////////////////////////////////////////////////////


// __global__ void KERNEL_interaction3D_Dispersion(int_t inout,int_t*g_str,int_t*g_end,part1*P1,part2*P2,part3*P3)
// {
// 	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
// 	if(i>=k_num_part2) return;
// 	if(P1[i].i_type!=inout) return;

// 	int_t ptypei;
// 	int_t icell,jcell,kcell;
// 	Real xi,yi,zi,uxi,uyi,uzi,kci,eta;
// 	Real pi,hi,mi,mi8,mri,rhoi,tempi,visi,betai;
// 	Real diffi,concni;
// 	Real nxi,nyi,nzi,nmagi,sigmai;			// for surface tension
// 	Real nx_ci,ny_ci,nz_ci,nmag_ci,curvi; 	// for surface tension
// 	Real search_range,tmp_A,tmp_Rc,tmp_Rd;
// 	Real tmpx,tmpy,tmpz,tmpn,tmpd;
// 	Real tmp_fsn, tmp_fsd;

// 	ptypei=P1[i].p_type;

// 	xi=P1[i].x;
// 	yi=P1[i].y;
// 	zi=P1[i].z;
// 	uxi=P1[i].ux;
// 	uyi=P1[i].uy;
// 	uzi=P1[i].uz;
// 	hi=P1[i].h;
// 	tempi=P1[i].temp;
// 	pi=P1[i].pres;
// 	mi=P1[i].m;
// 	rhoi=P1[i].rho;

// 	tmp_A=calc_tmpA(hi);
// 	search_range=k_search_kappa*hi;	// search range

// 	// calculate I,J,K in cell
// 	if((k_x_max==k_x_min)){icell=0;}
// 	else{icell=min(floor((xi-k_x_min)/(k_x_max-k_x_min)*k_NI),k_NI-1);}
// 	if((k_y_max==k_y_min)){jcell=0;}
// 	else{jcell=min(floor((yi-k_y_min)/(k_y_max-k_y_min)*k_NJ),k_NJ-1);}
// 	if((k_z_max==k_z_min)){kcell=0;}
// 	else{kcell=min(floor((zi-k_z_min)/(k_z_max-k_z_min)*k_NK),k_NK-1);}
// 	// out-of-range handling
// 	if(icell<0) icell=0;	if(jcell<0) jcell=0;	if(kcell<0) kcell=0;

// 	tmpx=tmpy=tmpz=0.0;
// 	tmpn=0.0;
// 	tmpd=1.0;
// 	tmp_Rc=0.0;
// 	tmp_Rd=0.0;
// 	tmp_fsn=0.0;
// 	tmp_fsd=0.0;

// 	for(int_t z=-1;z<=1;z++){
// 		for(int_t y=-1;y<=1;y++){
// 			for(int_t x=-1;x<=1;x++){
// 				// int_t k=(icell+x)+k_NI*(jcell+y)+k_NI*k_NJ*(kcell+z);
// 				int_t k=idx_cell(icell+x,jcell+y,kcell+z);

// 				if(((icell+x)<0)||((icell+x)>(k_NI-1))||((jcell+y)<0)||((jcell+y)>(k_NJ-1))||((kcell+z)<0)||((kcell+z)>(k_NK-1))) continue;
// 				if(g_str[k]!=cu_memset){
// 					int_t fend=g_end[k];
// 					for(int_t j=g_str[k];j<fend;j++){
// 						Real xj,yj,zj,tdist;
// 						xj=P1[j].x;
// 						yj=P1[j].y;
// 						zj=P1[j].z;

// 						tdist=sqrt((xi-xj)*(xi-xj)+(yi-yj)*(yi-yj)+(zi-zj)*(zi-zj))+1e-20;
// 						if(tdist<search_range){
// 							int_t ptypej;
// 							Real tdwx,tdwy,tdwz,uxj,uyj,uzj,mj,tempj,rhoj,pj,hj,kcj,sum_con_H,diffj,concnj,tmprd;
// 							Real nx_cj,ny_cj,nz_cj,nmag_cj,Phi_s,tmpnt;	// for surface tension

// 							Real twij=calc_kernel_wij(tmp_A,hi,tdist);
// 							Real tdwij=calc_kernel_dwij(tmp_A,hi,tdist);

// 							tdwx=tdwij*(xi-xj)/tdist;
// 							tdwy=tdwij*(yi-yj)/tdist;
// 							tdwz=tdwij*(zi-zj)/tdist;

// 							ptypej=P1[j].p_type;
// 							uxj=P1[j].ux;
// 							uyj=P1[j].uy;
// 							uzj=P1[j].uz;
// 							mj=P1[j].m;
// 							tempj=P1[j].temp;
// 							rhoj=P1[j].rho;
// 							pj=P1[j].pres;
// 							hj=P1[j].h;


// 							if(ptypei==1 && ptypej==0){
// 								Real C_p=-mj*(pi+pj)/(rhoi*rhoj);
// 								tmpx+=C_p*tdwx;
// 								tmpy+=C_p*tdwy;
// 								tmpz+=C_p*tdwz;
// 							}

// 								tmp_Rd+=tmprd;
// 							}
// 						}
// 					}
// 				}
// 			}
// 		}
// 	}
// 	// z-directional gravitational force
// 	if(k_fg_solve) tmpz+=-Gravitational_CONST;

// 	P3[i].ftotalx=tmpx;
// 	P3[i].ftotaly=tmpy;
// 	P3[i].ftotalz=tmpz;

// 	P3[i].ftotal=sqrt(tmpx*tmpx+tmpy*tmpy+tmpz*tmpz);

// }

__global__ void KERNEL_clc_mesh2D(int_t*g_str,int_t*g_end,part1*P1,mesh*mesh,int numx, Real xspan, Real yspan)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;

	int_t mi, mj;

	mi = floor((P1[i].x+xspan/2)/xspan+0.00001);
	mj = floor((P1[i].y+yspan/2)/yspan+0.00001);


	int_t midx = mj*numx+mi;

	mesh[midx].partnum = mesh[midx].partnum + 1.0;

}
