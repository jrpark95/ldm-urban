
// void read_CFD_data(cfd_data_2d* cfd_data, int counting, Real* xmin_r, Real* xmax_r, Real* xspan_r, Real* ymin_r, Real* ymax_r, Real* yspan_r);
// void read_CFD_data_3D(cfd_data_2d* cfd_data, int counting, Real* xmin_r, Real* xmax_r, Real* xspan_r, Real* ymin_r, Real* ymax_r, Real* yspan_r, Real* zmin_r, Real* zmax_r, Real* zspan_r);
// int count_CFD_data();
// void write_cfd_data(cfd_mesh* cfd, cfd_data_2d* cfd_data, int counting, Real xmin, Real xmax, Real xspan, Real ymin, Real ymax, Real yspan, Real zmin, Real zmax, Real zspan);
// void write_cfd_data_avg(cfd_mesh* cfd, int counting, Real xmin, Real xmax, Real xspan, Real ymin, Real ymax, Real yspan, Real zmin, Real zmax, Real zspan);

//-------------------------------------------------------------------------------------------------
// 모든 입자 계산을 수행하는 주함수
//-------------------------------------------------------------------------------------------------
void SOPHIA_LDM(int_t*g_idx,int_t*p_idx,int_t*g_idx_in,int_t*p_idx_in,int_t*g_str,int_t*g_end,
									part1*dev_P1,part1*dev_SP1,part2*dev_P2,part2*dev_SP2,part3*dev_P3,
									int_t*p2p_af_in,int_t*p2p_idx_in,int_t*p2p_af,int_t*p2p_idx,
									void*dev_sort_storage,size_t*sort_storage_bytes,part1*file_P1,int tid,
									windab_gdas* dev_WAB, float* dev_pblh, int num_u, int num_v, int num_w, int num_t)
{
	dim3 b,t;
	t.x=128;
	int s=sizeof(int)*(t.x+1);
	

	particle_releasing_Dispersion<<<b,t>>>(dt,time,time_end,dev_P1);


	if(time_type==Pre_Cor){
		b.x=(num_part2-1)/t.x+1;
		KERNEL_clc_predictor_Dispersion<<<b,t>>>(dt,time,dev_P1,dev_P2,dev_P3);
		cudaDeviceSynchronize();
	}

	int idxx;

 	b.x=(num_part2-1)/t.x+1;

	int timestep = 0;

	for(int nt=0; nt<num_t-1; nt++) {
		if(time>=nt*3*3600&&time<(nt+1)*3*3600) {
			timestep = nt;
		}
	}
	
	KERNEL_time_update_Dispersion_1<<<b,t>>>(dt,time,time_end,dev_P1,dev_P2);
	cudaDeviceSynchronize();

	if((count%freq_output)==0){
			printf("save plot...........................\n");
			cudaMemcpy(file_P1,dev_P1,num_part2*sizeof(part1),cudaMemcpyDeviceToHost);
			save_vtk_bin_single(file_P1);
			printf("time = %5.6f\n\n\n",time);	
			cudaDeviceSynchronize();

	 }
}

void SOPHIA_LDM_2d_spray(int_t*g_idx,int_t*p_idx,int_t*g_idx_in,int_t*p_idx_in,int_t*g_str,int_t*g_end,
	part1*dev_P1,part1*dev_SP1,part2*dev_P2,part2*dev_SP2,part3*dev_P3,
	int_t*p2p_af_in,int_t*p2p_idx_in,int_t*p2p_af,int_t*p2p_idx,
	void*dev_sort_storage,size_t*sort_storage_bytes,part1*file_P1,int tid,mesh*host_mesh,mesh*device_mesh)
{

	dim3 b,t;
	t.x=128;
	int s=sizeof(int)*(t.x+1);


	particle_releasing_Dispersion<<<b,t>>>(dt,time,time_end,dev_P1);

	if(time_type==Pre_Cor){
		b.x=(num_part2-1)/t.x+1;
		KERNEL_clc_predictor_Dispersion<<<b,t>>>(dt,time,dev_P1,dev_P2,dev_P3);
		cudaDeviceSynchronize();
	}

	b.x=(num_part2-1)/t.x+1;

	KERNEL_time_update_Dispersion_1<<<b,t>>>(dt,time,time_end,dev_P1,dev_P2);

	cudaDeviceSynchronize();

	if((count%freq_output)==0){

		printf("save plot...........................\n");
		cudaMemcpy(file_P1,dev_P1,num_part2*sizeof(part1),cudaMemcpyDeviceToHost);
		cudaMemcpy(host_mesh,device_mesh,num_part*sizeof(mesh),cudaMemcpyDeviceToHost);

		save_vtk_bin_single(file_P1);
		printf("time = %5.6f\n\n\n",time);	
		cudaDeviceSynchronize();

		for(int i=0; i<200*600; i++){

			host_mesh[i].partnum = 0;

		}
	}

}

void SOPHIA_LDM_CFD(int_t*g_idx,int_t*p_idx,int_t*g_idx_in,int_t*p_idx_in,int_t*g_str,int_t*g_end,
	part1*dev_P1,part1*dev_SP1,part2*dev_P2,part2*dev_SP2,part3*dev_P3,
	int_t*p2p_af_in,int_t*p2p_idx_in,int_t*p2p_af,int_t*p2p_idx,
	void*dev_sort_storage,size_t*sort_storage_bytes,part1*file_P1,int tid, cfd_mesh* dev_cfd, Real xmin, Real xmax, Real xspan, Real ymin, Real ymax, Real yspan, Real zmin, Real zmax, Real zspan, mesh*host_mesh,mesh*device_mesh,int* meshsum,mesh*host_mesh_small)
{

	int debug;
	dim3 b,t;
	t.x=128;
	int s=sizeof(int)*(t.x+1);

	
	int numx = round((xmax-xmin)/xspan);
	int numy = round((ymax-ymin)/yspan);
	int numz;
	
	if(IS3D){
		numz = round((zmax-zmin)/zspan);
	}
	else{
		numz = 1;
	}
	

	//printf("numx = %d, numy = %d, numz = %d\n", numx, numy, numz);


	b.x=(num_part2-1)/t.x+1;
	particle_releasing_Dispersion<<<b,t>>>(dt,time,time_end,dev_P1);

	if(time_type==Pre_Cor){
		b.x=(num_part2-1)/t.x+1;
		KERNEL_clc_predictor_Dispersion<<<b,t>>>(dt,time,dev_P1,dev_P2,dev_P3);
		//KERNEL_clc_predictor_Dispersion_GV<<<b,t>>>(dt,time,dev_P1,dev_P2,dev_P3);
		cudaDeviceSynchronize();
	}

	b.x=(num_part2-1)/t.x+1;
	// KERNEL_boundary_particle_handling_1<<<b,t>>>(dt,time,time_end,dev_P1,dev_P2);
	//KERNEL_boundary_particle_handling_2<<<b,t>>>(dt,time,time_end,dev_P1,dev_P2);
	//KERNEL_boundary_particle_handling_3D<<<b,t>>>(dt,time,time_end,dev_P1,dev_P2);
	//KERNEL_boundary_particle_handling_3D1<<<b,t>>>(dt,time,time_end,dev_P1,dev_P2,xmin,xmax,xspan,ymin,ymax,yspan,zmin,zmax,zspan);
	cudaDeviceSynchronize();

	b.x=(num_part2-1)/t.x+1;
	if(IS3D){
		
		KERNEL_time_update_CFD_3D<<<b,t>>>(dt,time,time_end,dev_P1,dev_P2,dev_cfd,xmin,xmax,xspan,ymin,ymax,yspan,zmin,zmax,zspan);

		// else{
		// 	KERNEL_time_update_CFD_3D_back<<<b,t>>>(dt,time,time_end,dev_P1,dev_P2,dev_cfd,xmin,xmax,xspan,ymin,ymax,yspan,zmin,zmax,zspan);
		// }
	}
	else{
		KERNEL_time_update_CFD<<<b,t>>>(dt,time,time_end,dev_P1,dev_P2,dev_cfd,xmin,xmax,xspan,ymin,ymax,yspan);
	}
	cudaDeviceSynchronize();

	if((count%freq_output)==0){

		cudaMemcpy(file_P1,dev_P1,num_part2*sizeof(part1),cudaMemcpyDeviceToHost);
		printf("save plot...........................\n");
		save_vtk_bin_single(file_P1);
		printf("time = %5.6f\n\n\n",time);	

	}


	// if((count%freq_output)==0){

	// 	cudaMemcpy(file_P1,dev_P1,num_part2*sizeof(part1),cudaMemcpyDeviceToHost);

	// 	for(int i=0; i<num_part2; i++){
	
	// 		if(file_P1[i].i_type == 3) continue;

	// 		int_t mi, mj, mk, midx;

	// 		if(IS3D){
	// 			mi = floor((file_P1[i].x+xspan/3/2)/(xspan/3)+0.00001*SIZ);
	// 			mj = floor((file_P1[i].y+yspan/3/2)/(yspan/3)+0.00001*SIZ);
	// 			mk = floor((file_P1[i].z+zspan/3/2)/(zspan/3)+0.00001*SIZ);
	// 			//midx = mj*numx*numz*9+mi*numz*3+mk;
	// 			midx = mk*numx*numy*9+mj*numx*3+mi;
	// 		}
	// 		else{
	// 			mi = floor((file_P1[i].x+xspan/3/2)/(xspan/3)+0.00001*SIZ);
	// 			mj = floor((file_P1[i].y+yspan/3/2)/(yspan/3)+0.00001*SIZ);
	// 			midx = mj*numx*3+mi;
	// 		}

	// 		host_mesh[midx].partnum = host_mesh[midx].partnum + 1.0;
	// 	}

	// 	printf("save plot...........................\n");
	// 	save_vtk_bin_single(file_P1);
	// 	save_plot_mesh_3D2(host_mesh, numx, numy, numz);
	// 	printf("time = %5.6f\n\n\n",time);	

	// 	for (int i=0; i<numx*numy*numz*27; i++){
	// 		host_mesh[i].partnum =0;
	// 	}

	// 	if(time>=time_end-100*freq_output*dt) {

	// 		// for(int i=0; i<num_part2; i++){
	
	// 		// 	if(file_P1[i].i_type == 3) continue;
	
	// 		// 	int_t mi, mj, mk, midx;

	// 		// 	if(IS3D){
	// 		// 		mi = floor((file_P1[i].x+xspan/3/2)/(xspan/3)+0.00001*SIZ);
	// 		// 		mj = floor((file_P1[i].y+yspan/3/2)/(yspan/3)+0.00001*SIZ);
	// 		// 		mk = floor((file_P1[i].z+zspan/3/2)/(zspan/3)+0.00001*SIZ);
	// 		// 		//midx = mj*numx*numz*9+mi*numz*3+mk;
	// 		// 		midx = mk*numx*numy*9+mj*numx*3+mi;
	// 		// 	}
	// 		// 	else{
	// 		// 		mi = floor((file_P1[i].x+xspan/3/2)/(xspan/3)+0.00001*SIZ);
	// 		// 		mj = floor((file_P1[i].y+yspan/3/2)/(yspan/3)+0.00001*SIZ);
	// 		// 		midx = mj*numx*3+mi;
	// 		// 	}


	// 		// 	//printf("x=%f, y=%f\ni=%d, j=%d\nidx=%d\n",file_P1[i].x,file_P1[i].y,mi,mj,midx);
			
	// 		// 	host_mesh[midx].partnum = host_mesh[midx].partnum + 1.0;
	// 		// }

	// 		for(int i=0; i<num_part2; i++){
	
	// 			if(file_P1[i].i_type == 3) continue;
	
	// 			int_t mi, mj, mk, midx;

	// 			if(IS3D){
	// 				mi = floor((file_P1[i].x+xspan/2)/(xspan)+0.00001*SIZ);
	// 				mj = floor((file_P1[i].y+yspan/2)/(yspan)+0.00001*SIZ);
	// 				mk = floor((file_P1[i].z+zspan/2)/(zspan)+0.00001*SIZ);
	// 				midx = mj*numx*numz+mi*numz+mk;
	// 			}
	// 			else{
	// 				mi = floor((file_P1[i].x+xspan/2)/(xspan)+0.00001*SIZ);
	// 				mj = floor((file_P1[i].y+yspan/2)/(yspan)+0.00001*SIZ);
	// 				midx = mj*numx+mi;
	// 			}

	// 			if(IS3D){
	// 				if(midx>=numx*numy*numz) continue;
	// 			}
	// 			else{
	// 				if(midx>=numx*numy) continue;
	// 			}


	// 			//printf("x=%f, y=%f\ni=%d, j=%d\nidx=%d\n",file_P1[i].x,file_P1[i].y,mi,mj,midx);
			
	// 			host_mesh_small[midx].partnum = host_mesh_small[midx].partnum + 1.0;
	// 		}

	// 		*meshsum += 1;
	// 		printf("meshsum = %d\n", *meshsum);
	// 	}


	// 	if(time>=time_end-freq_output*dt) {

	// 		double cavg[numx] = {0.0,};
	// 		double cmax[numx] = {0.0,};
	// 		double cstdev[numx] = {0.0,};
	// 		double sum = 0;

	// 		if(IS3D){
	// 			for(int i=0; i<numx*3; i++) {
	// 				for(int j=0; j<numy*3; j++) {
	// 					for(int k=0; k<numz*3; k++){
	// 						//host_mesh[j*numx*numz*9+i*numz*3+k].partnum /= double(*meshsum);
	// 					}
	// 				}
	// 			}
	
	// 			for(int i=0; i<numx; i++) {
	// 				for(int j=0; j<numy; j++) {
	// 					for(int k=0; k<numz; k++){
	// 						host_mesh_small[j*numx*numz+i*numz+k].partnum /= double(*meshsum);
	// 					}
	// 				}
	// 			}

	// 			//save_plot_mesh_3D2(host_mesh, numx, numy, numz);
	// 			save_num_density_3D(host_mesh_small, numx, numy, numz);
	// 		}
	// 		else{
	// 			for(int i=0; i<numx*3; i++) {
	// 				for(int j=0; j<numy*3; j++) {
	// 					host_mesh[j*numx*3+i].partnum /= double(*meshsum);
	// 				}
	// 			}
	
	// 			for(int i=0; i<numx; i++) {
	// 				for(int j=0; j<numy; j++) {
	// 					host_mesh_small[j*numx+i].partnum /= double(*meshsum);
	// 				}
	// 			}

	// 			save_plot_mesh_2D(host_mesh, numx, numy);
	// 			save_num_density(host_mesh_small, numx, numy);
	
	// 			for(int i=0; i<numx; i++) {
	// 				sum = 0;
	// 				for(int j=0; j<numy; j++) {
	// 					sum += host_mesh[j*numx+i].partnum;
	// 				}
	// 				cavg[i] = double(sum)/double(numy);
	// 			}
				
	// 			double max = 0;
	
	// 			for(int i=0; i<numx; i++) {
	// 				max = 0;
	// 				for(int j=0; j<numy; j++) {
	// 					if(max<=host_mesh[j*numx+i].partnum) max=host_mesh[j*numx+i].partnum;
	// 				}
	// 				cmax[i] = max;
	// 				//printf("%d\n", carray[i]);
	// 			}
	// 			save_graph(cavg, cmax, numx);
	// 		}

	// 	}
	// 	cudaDeviceSynchronize();

	// }

}


void SOPHIA_single(int_t*g_idx,int_t*p_idx,int_t*g_idx_in,int_t*p_idx_in,int_t*g_str,int_t*g_end,
									part1*dev_P1,part1*dev_SP1,part2*dev_P2,part2*dev_SP2,part3*dev_P3,
									int_t*p2p_af_in,int_t*p2p_idx_in,int_t*p2p_af,int_t*p2p_idx,
									void*dev_sort_storage,size_t*sort_storage_bytes,part1*file_P1,int tid)
{
	dim3 b,t;
	t.x=128;
	int s=sizeof(int)*(t.x+1);

	//-------------------------------------------------------------------------------------------------
	// PREDICTOR (Optional)
	//-------------------------------------------------------------------------------------------------

	if(time_type==Pre_Cor){
		b.x=(num_part2-1)/t.x+1;
		KERNEL_clc_predictor<<<b,t>>>(dt,time,dev_P1,dev_P2,dev_P3);
		cudaDeviceSynchronize();
	}




	//-------------------------------------------------------------------------------------------------
	// 주변입자 검색
	//-------------------------------------------------------------------------------------------------

	
	// g_str을 리셋
	cudaMemset(g_str,cu_memset,sizeof(int_t)*num_cells);

	// 입자의 셀번호 계산
	b.x=(num_part2-1)/t.x+1;
	KERNEL_index_particle_to_cell<<<b,t>>>(g_idx_in,p_idx_in,dev_P1);
	cudaDeviceSynchronize();

	// 셀번호를 바탕으로 정렬
	cub::DeviceRadixSort::SortPairs(dev_sort_storage,*sort_storage_bytes,g_idx_in,g_idx,p_idx_in,p_idx,num_part2);
	cudaDeviceSynchronize();

	// 정렬한 입자를 재배치
	b.x=(num_part2-1)/t.x+1;
	KERNEL_reorder<<<b,t,s>>>(g_idx,p_idx,g_str,g_end,dev_P1,dev_P2,dev_SP1,dev_SP2);
	cudaDeviceSynchronize();

	// 일부 입자정보 리셋
	cudaMemset(dev_P3,0,sizeof(part3)*num_part2);
	

	// 입자정보를 P1 에 복사
	cudaMemcpy(dev_P1,dev_SP1,sizeof(part1)*num_part2,cudaMemcpyDeviceToDevice);
	pthread_barrier_wait(&barrier);


	// -------------------------------------------------------------------------------------------------
	// 계산 준비: gradient correction, filter, reference density, p_type switch, penetration, density gradient
	// -------------------------------------------------------------------------------------------------

 	b.x=(num_part2-1)/t.x+1;

	// 미분보정필터 계산
	if((kgc_solve>0)||(delSPH_solve==Antuono))	gradient_correction(g_str,g_end,dev_SP1,dev_P3);

	// 표면장력 해석을 위한 color field 계산
	if(fs_solve){
		if(dim==2) KERNEL_clc_color_field2D<<<b,t>>>(g_str,g_end,dev_SP1,dev_P3);
		if(dim==3) KERNEL_clc_color_field3D<<<b,t>>>(g_str,g_end,dev_SP1,dev_P3);
		cudaDeviceSynchronize();
	}

	// filter, reference density, p_type switch, penetration, normal gradient etc
	if(dim==2) KERNEL_clc_prep2D<<<b,t>>>(g_str,g_end,dev_SP1, dev_SP2, dev_P3, count);
	if(dim==3) KERNEL_clc_prep3D<<<b,t>>>(g_str,g_end,dev_SP1, dev_SP2, dev_P3, count);
	cudaDeviceSynchronize();

	// 경계조건 (BOUNDARY CONDITION)
	if((noslip_bc==1)||(penetration_solve==1)){
		if(dim==2) KERNEL_boundary2D<<<b,t>>>(g_str,g_end,dev_SP1);
		if(dim==3) KERNEL_boundary3D<<<b,t>>>(g_str,g_end,dev_SP1);
		cudaDeviceSynchronize();
	}


	// -------------------------------------------------------------------------------------------------
	// 밀도 계산
	// -------------------------------------------------------------------------------------------------

	if(rho_type==Mass_Sum){
		if(dim==2) KERNEL_clc_mass_sum_norm2D<<<b,t>>>(g_str,g_end,dev_SP1,dev_SP2);
		if(dim==3) KERNEL_clc_mass_sum_norm3D<<<b,t>>>(g_str,g_end,dev_SP1,dev_SP2);
		cudaDeviceSynchronize();
	}
	else {
		if(dim==2) KERNEL_clc_continuity_norm2D<<<b,t>>>(g_str,g_end,dev_SP1,dev_SP2,dev_P3);
		if(dim==3) KERNEL_clc_continuity_norm3D<<<b,t>>>(g_str,g_end,dev_SP1,dev_SP2,dev_P3);
		cudaDeviceSynchronize();

		if(false){
			if((count>0)&&(freq_mass_sum>0)&&(count%freq_mass_sum==0)){
				if(dim==2) KERNEL_renormalization_norm2D<<<b,t>>>(g_str,g_end,dev_SP1,dev_SP2,dev_P3);
				if(dim==3) KERNEL_renormalization_norm3D<<<b,t>>>(g_str,g_end,dev_SP1,dev_SP2,dev_P3);
				cudaDeviceSynchronize();
			}
		}
		
	}

	// -------------------------------------------------------------------------------------------------
	// 필터 계산
	// -------------------------------------------------------------------------------------------------
	if((count%freq_filt)==0){
		if(dim==2) KERNEL_clc_filter2D<<<b,t>>>(g_str,g_end,dev_SP1);
		if(dim==3) KERNEL_clc_filter3D<<<b,t>>>(g_str,g_end,dev_SP1);
		cudaDeviceSynchronize();
	}
	
	//-------------------------------------------------------------------------------------------------
	// 압력 계산
	//-------------------------------------------------------------------------------------------------

	b.x=(num_part2-1)/t.x+1;
	KERNEL_EOS<<<b,t>>>(dev_SP1,dev_SP2);
	cudaDeviceSynchronize();


	//-------------------------------------------------------------------------------------------------
	// 입자 상호작용 계산 (힘, 열전달, 확산)
	//-------------------------------------------------------------------------------------------------

	b.x=(num_part2-1)/t.x+1;
	if(dim==2) KERNEL_interaction2D<<<b,t>>>(1,g_str,g_end,dev_SP1,dev_SP2,dev_P3,dev_P1);
	if(dim==3) KERNEL_interaction3D<<<b,t>>>(1,g_str,g_end,dev_SP1,dev_SP2,dev_P3);
	cudaDeviceSynchronize();


	//-------------------------------------------------------------------------------------------------
	// 시간 적분 (Time Integration)
	//-------------------------------------------------------------------------------------------------

	b.x=(num_part2-1)/t.x+1;

	
	KERNEL_time_update_single<<<b,t>>>(dt,dev_SP1,dev_P1,dev_SP2,dev_P3);

	cudaDeviceSynchronize();



	if(xsph_solve)
	{
		b.x=(num_part2-1)/t.x+1;
		if(dim==2) KERNEL_xsph2D<<<b,t>>>(1,g_str,g_end,dt,time,dev_SP1,dev_P1,dev_SP2);
		if(dim==3) KERNEL_xsph3D<<<b,t>>>(1,g_str,g_end,dt,time,dev_SP1,dev_P1,dev_SP2);
		cudaDeviceSynchronize();
	}


	//-------------------------------------------------------------------------------------------------
	// Open Boudnary
	//-------------------------------------------------------------------------------------------------

	if(open_boundary>0)
	{
		KERNEL_open_boundary<<<b,t>>>(dt,dev_SP1,dev_P1,dev_SP2,dev_P3,space,Nsx,Nsz);
		cudaDeviceSynchronize();
		if(dim==2){
			KERNEL_open_boundary_correction2D<<<b,t>>>(g_str,g_end,dev_P1,dev_P3);
			cudaDeviceSynchronize();
			KERNEL_open_boundary_extrapolation2D<<<b,t>>>(g_str,g_end,dev_P1,dev_P3,count);
			cudaDeviceSynchronize();
		}else if(dim==3){

		}

		if((open_boundary==2)) {																						//(CAUTION)
			if (dim==2) KERNEL_periodic2D<<<b,t>>>(g_str,g_end,dev_SP1,dev_P1,dev_SP2);
			if (dim==3) KERNEL_periodic3D<<<b,t>>>(g_str,g_end,dev_SP1,dev_P1,dev_SP2);
			cudaDeviceSynchronize();
		}
	}


	if(pst_solve==1){
		KERNEL_clc_wendland2_w_dx<<<b,t>>>(dev_P1);
		cudaDeviceSynchronize();
		if(dim==2) KERNEL_clc_particle_shifting_lind2D<<<b,t>>>(g_str,g_end,dev_P1,dev_SP2,dev_P3,dt);
		if(dim==3) KERNEL_clc_particle_shifting_lind3D<<<b,t>>>(g_str,g_end,dev_P1,dev_SP2,dev_P3,dt);
		cudaDeviceSynchronize();
	}


	//-------------------------------------------------------------------------------------------------
	// 출력
	//-------------------------------------------------------------------------------------------------

	if((count%freq_output)==0){
			printf("save plot...........................\n");
			cudaMemcpy(file_P1,dev_P1,num_part2*sizeof(part1),cudaMemcpyDeviceToHost);
			//save_plot_fluid_vtk_bin(file_P1);
			save_vtk_bin_single(file_P1);
			printf("time = %5.6f\n\n\n",time);	
			cudaDeviceSynchronize();

	 }
}


//-------------------------------------------------------------------------------------------------
// 모든 입자 계산을 수행하는 주함수
//-------------------------------------------------------------------------------------------------
void SOPHIA_multi(int_t*g_idx,int_t*p_idx,int_t*g_idx_in,int_t*p_idx_in,int_t*g_str,int_t*g_end,
									part1*dev_P1,part1*dev_SP1,part2*dev_P2,part2*dev_SP2,part3*dev_P3,
									int_t*p2p_af_in,int_t*p2p_idx_in,int_t*p2p_af,int_t*p2p_idx,
									void*dev_sort_storage,size_t*sort_storage_bytes,part1*file_P1,int tid)
{

	dim3 b,t;
	t.x=128;
	int s=sizeof(int)*(t.x+1);


	//-------------------------------------------------------------------------------------------------
	// PREDICTOR (Optional)
	//-------------------------------------------------------------------------------------------------
	if(time_type==Pre_Cor){
		b.x=(num_part2-1)/t.x+1;
		KERNEL_clc_predictor<<<b,t>>>(dt,time,dev_P1,dev_P2,dev_P3);
		cudaDeviceSynchronize();
	}


	//-------------------------------------------------------------------------------------------------
	// 주변입자 검색
	//-------------------------------------------------------------------------------------------------

		// g_str을 리셋
		cudaMemset(g_str,cu_memset,sizeof(int_t)*num_cells);

		// 입자의 i_type을 재계산
		b.x=(num_part2-1)/t.x+1;
		inner_outer_particle<<<b,t>>>(dev_P1,tid);
		cudaDeviceSynchronize();

		// 입자의 셀번호 계산
		b.x=(num_part2-1)/t.x+1;
		KERNEL_index_particle_to_cell<<<b,t>>>(g_idx_in,p_idx_in,dev_P1);
		cudaDeviceSynchronize();

		// 셀번호를 바탕으로 정렬
		cub::DeviceRadixSort::SortPairs(dev_sort_storage,*sort_storage_bytes,g_idx_in,g_idx,p_idx_in,p_idx,num_part2);
		cudaDeviceSynchronize();

		// 정렬한 입자를 재배치
		b.x=(num_part2-1)/t.x+1;
		KERNEL_reorder<<<b,t,s>>>(g_idx,p_idx,g_str,g_end,dev_P1,dev_P2,dev_SP1,dev_SP2);
		cudaDeviceSynchronize();

		// 일부 입자정보 리셋
		cudaMemset(dev_P3,0,sizeof(part3)*num_part2);

		// 입자정보를 P1 에 복사
		cudaMemcpy(dev_P1,dev_SP1,sizeof(part1)*num_part2,cudaMemcpyDeviceToDevice);
		pthread_barrier_wait(&barrier);


		//-------------------------------------------------------------------------------------------------
		// 계산 준비: gradient correction, filter, reference density, p_type switch, penetration, density gradient
		//-------------------------------------------------------------------------------------------------

	 	b.x=(num_part2-1)/t.x+1;

		// 미분보정필터 계산
		if((kgc_solve>0)||(delSPH_solve==Antuono))	gradient_correction(g_str,g_end,dev_SP1,dev_P3);


		// 표면장력 해석을 위한 color field 계산
		if(fs_solve){
			if(dim==2) KERNEL_clc_color_field2D<<<b,t>>>(g_str,g_end,dev_SP1,dev_P3);
			if(dim==3) KERNEL_clc_color_field3D<<<b,t>>>(g_str,g_end,dev_SP1,dev_P3);
			cudaDeviceSynchronize();
		}

		// filter, reference density, p_type switch, penetration, etc
		if(dim==2) KERNEL_clc_prep2D<<<b,t>>>(g_str,g_end,dev_SP1, dev_SP2, dev_P3, count);
		if(dim==3) KERNEL_clc_prep3D<<<b,t>>>(g_str,g_end,dev_SP1, dev_SP2, dev_P3, count);
		cudaDeviceSynchronize();

		// 경계조건 (BOUNDARY CONDITION)
		if((noslip_bc==1)||(penetration_solve==1)){
			if(dim==2) KERNEL_boundary2D<<<b,t>>>(g_str,g_end,dev_SP1);
			if(dim==3) KERNEL_boundary3D<<<b,t>>>(g_str,g_end,dev_SP1);
			cudaDeviceSynchronize();
		}


		//-------------------------------------------------------------------------------------------------
		// 밀도 계산
		//-------------------------------------------------------------------------------------------------

		if(rho_type==Mass_Sum){
			if(dim==2) KERNEL_clc_mass_sum_norm2D<<<b,t>>>(g_str,g_end,dev_SP1,dev_SP2);
			if(dim==3) KERNEL_clc_mass_sum_norm3D<<<b,t>>>(g_str,g_end,dev_SP1,dev_SP2);
			cudaDeviceSynchronize();
		}
		else {
			if(dim==2) KERNEL_clc_continuity_norm2D<<<b,t>>>(g_str,g_end,dev_SP1,dev_SP2,dev_P3);
			if(dim==3) KERNEL_clc_continuity_norm3D<<<b,t>>>(g_str,g_end,dev_SP1,dev_SP2,dev_P3);
			cudaDeviceSynchronize();

			if((count>0)&&(freq_mass_sum>0)&&(count%freq_mass_sum==0)){
				if(dim==2) KERNEL_renormalization_norm2D<<<b,t>>>(g_str,g_end,dev_SP1,dev_SP2,dev_P3);
				if(dim==3) KERNEL_renormalization_norm3D<<<b,t>>>(g_str,g_end,dev_SP1,dev_SP2,dev_P3);
				cudaDeviceSynchronize();
			}
		}


		//-------------------------------------------------------------------------------------------------
		// 압력 계산
		//-------------------------------------------------------------------------------------------------

		b.x=(num_part2-1)/t.x+1;
		KERNEL_EOS<<<b,t>>>(dev_SP1,dev_SP2);
		cudaDeviceSynchronize();


		//-------------------------------------------------------------------------------------------------
		// 입자 상호작용 계산 (힘, 열전달, 확산) [영역 1]
		//-------------------------------------------------------------------------------------------------

		b.x=(num_part2-1)/t.x+1;
		if(dim==2) KERNEL_interaction2D<<<b,t>>>(1,g_str,g_end,dev_SP1,dev_SP2,dev_P3,dev_P1);
		if(dim==3) KERNEL_interaction3D<<<b,t>>>(1,g_str,g_end,dev_SP1,dev_SP2,dev_P3);
		cudaDeviceSynchronize();


		//-------------------------------------------------------------------------------------------------
		// 시간 적분 (Time Integration) [영역 1]
		//-------------------------------------------------------------------------------------------------

		b.x=(num_part2-1)/t.x+1;
		KERNEL_time_update<<<b,t>>>(1,dt,dev_SP1,dev_P1,dev_SP2,dev_P3);
		cudaDeviceSynchronize();

		if(xsph_solve)
		{
			b.x=(num_part2-1)/t.x+1;
			if(dim==2) KERNEL_xsph2D<<<b,t>>>(1,g_str,g_end,dt,time,dev_SP1,dev_P1,dev_SP2);
			if(dim==3) KERNEL_xsph3D<<<b,t>>>(1,g_str,g_end,dt,time,dev_SP1,dev_P1,dev_SP2);
			cudaDeviceSynchronize();
		}

		pthread_barrier_wait(&barrier);


		//-------------------------------------------------------------------------------------------------
		// GPU 간 데이터 전송을 위한 준비
		//-------------------------------------------------------------------------------------------------

		// 전송용 데이터 저장소를 초기화
		cudaMemset(send_rSP1[tid],0,sizeof(part1)*num_p2p);
		cudaMemset(send_lSP1[tid],0,sizeof(part1)*num_p2p);
		cudaMemset(send_rSP3[tid],0,sizeof(p2p_part3)*num_p2p);
		cudaMemset(send_lSP3[tid],0,sizeof(p2p_part3)*num_p2p);

		// 오른쪽 GPU로 전송할 데이터 준비
		if(tid!=ngpu-1){
			// 데이터 저장소 초기화
			cudaMemset(p2p_af_in,0,sizeof(int_t)*num_part2);
			cudaMemset(p2p_idx_in,0,sizeof(int_t)*num_part2);
			cudaMemset(send_P1[tid],0,sizeof(part1)*num_part2);
			cudaMemset(send_P3[tid],0,sizeof(p2p_part3)*num_part2);

			// 전송할 입자를 걸러내기 위한 표식 (p2p_af_in)
			b.x=(num_part2-1)/t.x+1;
			right_send_particle<<<b,t>>>(p2p_af_in,p2p_idx_in,dev_P1,dev_P3,send_P1[tid],send_P3[tid],tid);
			cudaDeviceSynchronize();

			// 표식을 기준으로 입자 정렬
			cub::DeviceRadixSort::SortPairs(dev_sort_storage,*sort_storage_bytes,p2p_af_in,p2p_af,p2p_idx_in,p2p_idx,num_part2);
			cudaDeviceSynchronize();

			// P2P 데이터 재배치
			b.x=(num_p2p-1)/t.x+1;
			reorder_data_p2p<<<b,t>>>(p2p_af,p2p_idx,send_P1[tid],send_rSP1[tid],send_P3[tid],send_rSP3[tid]);
			cudaDeviceSynchronize();
		}

		// 왼쪽으로 GPU 전송할 데이터 준비
		if(tid!=0){
			// 데이터 저장소 초기화
			cudaMemset(p2p_af_in,0,sizeof(int_t)*num_part2);
			cudaMemset(p2p_idx_in,0,sizeof(int_t)*num_part2);
			cudaMemset(send_P1[tid],0,sizeof(part1)*num_part2);
			cudaMemset(send_P3[tid],0,sizeof(p2p_part3)*num_part2);

			// 전송할 입자를 걸러내기 위한 표식 (p2p_af_in)
			b.x=(num_part2-1)/t.x+1;
			left_send_particle<<<b,t>>>(p2p_af_in,p2p_idx_in,dev_P1,dev_P3,send_P1[tid],send_P3[tid],tid);
			cudaDeviceSynchronize();

			// 표식을 기준으로 입자 정렬
			cub::DeviceRadixSort::SortPairs(dev_sort_storage,*sort_storage_bytes,p2p_af_in,p2p_af,p2p_idx_in,p2p_idx,num_part2);
			cudaDeviceSynchronize();

			// P2P 데이터 재배치
			b.x=(num_p2p-1)/t.x+1;
			reorder_data_p2p<<<b,t>>>(p2p_af,p2p_idx,send_P1[tid],send_lSP1[tid],send_P3[tid],send_lSP3[tid]);
			cudaDeviceSynchronize();
		}

		pthread_barrier_wait(&barrier);


		//-------------------------------------------------------------------------------------------------
		// GPU 간 데이터 전송 실행
		//-------------------------------------------------------------------------------------------------

		int half=(int)(num_p2p*0.5)-1;
		if(tid!=ngpu-1){
			cudaMemcpyPeerAsync(recv_P1[tid+1],tid+1,send_rSP1[tid],tid,sizeof(part1)*half,str2[tid]);
			cudaMemcpyPeerAsync(recv_P3[tid+1],tid+1,send_rSP3[tid],tid,sizeof(p2p_part3)*half,str2[tid]);
		}
		if(tid!=0){
			cudaMemcpyPeerAsync(&recv_P1[tid-1][half],tid-1,send_lSP1[tid],tid,sizeof(part1)*half,str2[tid]);
			cudaMemcpyPeerAsync(&recv_P3[tid-1][half],tid-1,send_lSP3[tid],tid,sizeof(p2p_part3)*half,str2[tid]);
		}


		//-------------------------------------------------------------------------------------------------
		// 입자 힘 계산 [영역 0]
		//-------------------------------------------------------------------------------------------------

		b.x=(num_part2-1)/t.x+1;
		if(dim==2) KERNEL_interaction2D<<<b,t,0,str1[tid]>>>(0,g_str,g_end,dev_SP1,dev_SP2,dev_P3,dev_P1);
		if(dim==3) KERNEL_interaction3D<<<b,t,0,str1[tid]>>>(0,g_str,g_end,dev_SP1,dev_SP2,dev_P3);
		cudaDeviceSynchronize();


		//-------------------------------------------------------------------------------------------------
		// 시간 적분 (Time Integration) [영역 0]
		//-------------------------------------------------------------------------------------------------

		b.x=(num_part2-1)/t.x+1;
		KERNEL_time_update<<<b,t>>>(0,dt,dev_SP1,dev_P1,dev_SP2,dev_P3);
		cudaDeviceSynchronize();

		if(xsph_solve)
		{
			b.x=(num_part2-1)/t.x+1;
			if(dim==2) KERNEL_xsph2D<<<b,t>>>(0,g_str,g_end,dt,time,dev_SP1,dev_P1,dev_SP2);
			if(dim==3) KERNEL_xsph3D<<<b,t>>>(0,g_str,g_end,dt,time,dev_SP1,dev_P1,dev_SP2);
			cudaDeviceSynchronize();
		}


		//-------------------------------------------------------------------------------------------------
		// p2p 데이터 전송
		//-------------------------------------------------------------------------------------------------

		// Recieve Data Copy to Each GPUs Particle Data
		b.x=(num_part2-1)/t.x+1;
		initial_particle<<<b,t>>>(dev_P1,tid);
		cudaDeviceSynchronize();

		pthread_barrier_wait(&barrier);

		// 각 GPU의 저장소(recv_P1, recv_P3)로 들어온 데이터를 각 입자들(dev_TSP1, dev_TSP3)로 복사
		b.x=(num_p2p-1)/t.x+1;
		p2p_copyData<<<b,t>>>(dev_P1,dev_P3,recv_P1[tid],recv_P3[tid],tid);
		cudaDeviceSynchronize();

		// 저장소의 정보를 0으로 리셋
		cudaMemset(recv_P3[tid],0,sizeof(p2p_part3)*num_p2p);

		pthread_barrier_wait(&barrier);


	//-------------------------------------------------------------------------------------------------
	// 출력
	//-------------------------------------------------------------------------------------------------
	if((count%freq_output)==0){
			printf("save plot...........................\n");
		 	//if(tid==0){
			// copy device to host
			cudaMemcpy(file_P1,dev_P1,num_part2*sizeof(part1),cudaMemcpyDeviceToHost);
			// ACSII
			//if(ngpu==1) save_plot_fluid_vtk2(file_P1);
			//else save_plot_fluid_vtk2_multi(file_P1,tid);

			//Binary
			if(ngpu==1)	save_plot_fluid_vtk_bin(file_P1);			//save_plot_fluid_vtk_bin2(file_P1); //save_plot_fluid_vtk_bin_test(file_P1);
			else save_plot_fluid_vtk_bin3_test(file_P1,tid);	//save_plot_fluid_vtk_bin3(file_P1,tid);
			//else save_plot_fluid_vtk_bin3_test(file_P1,tid);
		 //}
		 	printf("time = %5.6f\n\n\n",time);
	}
	pthread_barrier_wait(&barrier);
}



//-------------------------------------------------------------------------------------------------
// SOPHIA 메인 코드
//-------------------------------------------------------------------------------------------------
void*WCSPH_Calc(void*arg){

	// 함수의 인자를 받아서 tid 에 저장 (tid = gpu 번호)
	int*idPtr,tid;
	idPtr=(int*)arg;
	tid=*idPtr;
	char* debug;
	// timestep control 을 위한 변수 설정
	Real dt_CFL,V_MAX,K_stiff,eta;
	Real h0=HP1[0].h;

	dt_CFL=V_MAX=K_stiff=eta=0.0;
	num_cells=clc_num_cells();

	count=floor(time/dt+0.5);

	int idx;
	int counting;
	Real xmin, xmax, xspan, ymin, ymax, yspan, zmin, zmax, zspan;


	double input_min[6];
	counting = count_CFD_data(input_min);

	xmin = 0.0;
	xmax = input_min[3]-input_min[0];
	ymin = 0.0;
	ymax = input_min[4]-input_min[1];
	zmin = 0.0;
	zmax = input_min[5]-input_min[2];
	xspan = 0.25;
	yspan = 0.25;
	zspan = 0.25;

	printf("%f, %f, %f\n",xmax, ymax, zmax);

	cfd_data_2d* cfd_data;
	cfd_data=(cfd_data_2d*)malloc(sizeof(cfd_data_2d)*counting);

	if(IS3D){
		//read_CFD_data_3D(cfd_data, counting, &xmin, &xmax, &xspan, &ymin, &ymax, &yspan, &zmin, &zmax, &zspan);
		read_CFD_data_3D_2(cfd_data, counting, input_min);
	}
	else{
		//read_CFD_data(cfd_data, counting, &xmin, &xmax, &xspan, &ymin, &ymax, &yspan);
	}

	int numx = round((xmax-xmin)/xspan);
	int numy = round((ymax-ymin)/yspan);
	int numz;

	if(IS3D){
		numz = round((zmax-zmin)/zspan);
	}
	else{
		numz = 1;
	}


	cfd_mesh* cfd = (cfd_mesh*)malloc(numx*numy*numz*sizeof(cfd_mesh));

	cfd_mesh* dev_cfd;
	cudaMalloc((void**)&dev_cfd, numx*numy*numz*sizeof(cfd_mesh));


	if(IS3D){
		write_cfd_data(cfd, cfd_data, counting, xmin, xmax, xspan, ymin, ymax, yspan, zmin, zmax, zspan);
		write_cfd_data_avg(cfd, counting, xmin, xmax, xspan, ymin, ymax, yspan, zmin, zmax, zspan);
	}
	else{
		write_cfd_data(cfd, cfd_data, counting, xmin, xmax, xspan, ymin, ymax, yspan, 10, 1, 1);
		write_cfd_data_avg(cfd, counting, xmin, xmax, xspan, ymin, ymax, yspan, 10, 1, 1);
	}

	cudaMemcpy(dev_cfd, cfd, numx*numy*numz*sizeof(cfd_mesh), cudaMemcpyHostToDevice);


	
	//if(abs(cfd_data[i].u)<1e-8&&abs(cfd_data[i].y-0.5)>1e-8&&abs(cfd_data[i].y)>1e-8) printf("u=0 at %f, %f\n", cfd_data[i].x, cfd_data[i].y);


	//xidx = floor((cfd_data[i].x-xmin)/(xspan));

	//printf("numx = %d, numy = %d\n", numx, numy);

	// for(int i=0; i<numx; i++){
	// 	for(int j=0; j<numy; j++){
	// 		if(abs(cfd[i*numy+j].u)<1e-8) printf("u=0 at %d, %d, %d\n", i, j, i*numy+j);
	// 		//printf("cfd[%d][%d].u = %f\n", i, j, cfd[i*numy+j].u);
	// 	}
	// }

	// scanf("%d", &numx);

	//mesh read //


	int meshnum = numx*numy*numz;
	int meshidx = 0;
	Real sizeofgrid = xspan;

	mesh*host_mesh;
	host_mesh=(mesh*)malloc(sizeof(mesh)*meshnum*(9+IS3D*18));

	mesh*host_mesh_small;
	host_mesh_small=(mesh*)malloc(sizeof(mesh)*meshnum);

	mesh*device_mesh;
	cudaMalloc((void**)&device_mesh,sizeof(mesh)*meshnum*(9+IS3D*18));

	memset(host_mesh,0,sizeof(mesh)*meshnum*(9+IS3D*18));

	memset(host_mesh_small,0,sizeof(mesh)*meshnum);

	cudaMemset(device_mesh,0,sizeof(mesh)*meshnum*(9+IS3D*18));

	if(IS3D){
		for(int i=0; i<numx*3; i++) {
			for(int j=0; j<numy*3; j++) {
				for(int k=0; k<numz*3; k++) {
					meshidx = j*numx*numz*9 + i*numz*3 + k;
					host_mesh[meshidx].x = float(i)*sizeofgrid/3 + sizeofgrid/6;
					host_mesh[meshidx].y = float(j)*sizeofgrid/3 + sizeofgrid/6;
					host_mesh[meshidx].z = float(k)*sizeofgrid/3 + sizeofgrid/6;
					host_mesh[meshidx].idx = meshidx;
				}
			}
		}
	
		for(int i=0; i<numx; i++) {
			for(int j=0; j<numy; j++) {
				for(int k=0; k<numz; k++) {
					meshidx = j*numx*numz + i*numz + k;
					host_mesh_small[meshidx].x = float(i)*sizeofgrid + sizeofgrid/2;
					host_mesh_small[meshidx].y = float(j)*sizeofgrid + sizeofgrid/2;
					host_mesh_small[meshidx].y = float(k)*sizeofgrid + sizeofgrid/2;
					host_mesh_small[meshidx].idx = meshidx;
				}
			}
		}
	}
	else{
		for(int i=0; i<numx*3; i++) {
			for(int j=0; j<numy*3; j++) {
				meshidx = j*numx*3 + i;
				host_mesh[meshidx].x = float(i)*sizeofgrid/3 + sizeofgrid/6;
				host_mesh[meshidx].y = float(j)*sizeofgrid/3 + sizeofgrid/6;
				host_mesh[meshidx].idx = meshidx;
			}
		}
	
		for(int i=0; i<numx; i++) {
			for(int j=0; j<numy; j++) {
				meshidx = j*numx + i;
				host_mesh_small[meshidx].x = float(i)*sizeofgrid + sizeofgrid/2;
				host_mesh_small[meshidx].y = float(j)*sizeofgrid + sizeofgrid/2;
				host_mesh_small[meshidx].idx = meshidx;
			}
		}
	}
	
	cudaMemcpy(device_mesh,host_mesh,sizeof(mesh)*meshnum*(9+IS3D*18),cudaMemcpyHostToDevice);



	//-------------------------------------------------------------------------------------------------
	// Device 입자 생성
	//-------------------------------------------------------------------------------------------------

	// 계산할 GPU 정의: tid=GPU number
	cudaSetDevice(tid);

	// GPU 내에 분기 생성 : stream is for run the kernel and memcpy peer to peer at the same time.
	cudaStreamCreate(&str1[tid]);
	cudaStreamCreate(&str2[tid]);

	// 출력할 변수 선언 및 메모리 할당
	part1*file_P1;
	file_P1=(part1*)malloc(sizeof(part1)*num_part2);
	memset(file_P1,0,sizeof(part1)*num_part2);


	//-------------------------------------------------------------------------------------------------
	// Device/GPU 변수 선언 및 메모리 할당
	//-------------------------------------------------------------------------------------------------

	// NNPS 관련 변수
	int_t*g_idx,*p_idx,*g_idx_in,*p_idx_in,*g_str,*g_end;

	// 주요 입자 변수
	part1*dev_P1,*dev_SP1;
	part2*dev_P2,*dev_SP2;
	part3*dev_SP3;

	// P2P 데이터 변수 선언
	int*p2p_af_in,*p2p_idx_in,*p2p_af,*p2p_idx;

	// NNPS 입자 메모리 할당
	cudaMalloc((void**)&g_idx,sizeof(int_t)*num_part2);
	cudaMalloc((void**)&p_idx,sizeof(int_t)*num_part2);
	cudaMalloc((void**)&g_idx_in,sizeof(int_t)*num_part2);
	cudaMalloc((void**)&p_idx_in,sizeof(int_t)*num_part2);
	cudaMalloc((void**)&g_str,sizeof(int_t)*num_cells);
	cudaMalloc((void**)&g_end,sizeof(int_t)*num_cells);

	// Device 입자 데이터 메모리 할당
	cudaMalloc((void**)&dev_P1,sizeof(part1)*num_part2);
	cudaMalloc((void**)&dev_SP1,sizeof(part1)*num_part2);
	cudaMalloc((void**)&dev_P2,sizeof(part2)*num_part2);
	cudaMalloc((void**)&dev_SP2,sizeof(part2)*num_part2);
	cudaMalloc((void**)&dev_SP3,sizeof(part3)*num_part2);

	// NNPS 메모리 초기화
	cudaMemset(g_idx_in,0,sizeof(int_t)*num_part2);
	cudaMemset(p_idx_in,0,sizeof(int_t)*num_part2);
	cudaMemset(g_idx,0,sizeof(int_t)*num_part2);
	cudaMemset(p_idx,0,sizeof(int_t)*num_part2);
	cudaMemset(g_str,cu_memset,sizeof(int_t)*num_cells);
	cudaMemset(g_end,0,sizeof(int_t)*num_cells);

	// Device 입자 메모리 초기화
	cudaMemset(dev_P1,0,sizeof(part1)*num_part2);
	cudaMemset(dev_SP1,0,sizeof(part1)*num_part2);
	cudaMemset(dev_P2,0,sizeof(part2)*num_part2);
	cudaMemset(dev_SP2,0,sizeof(part2)*num_part2);
	cudaMemset(dev_SP3,0,sizeof(part3)*num_part2);

	// P2P 데이터 메모리 할당
	if(ngpu>1){

		// P2P Data Sorting Variable
		cudaMalloc((void**)&p2p_af_in,sizeof(int_t)*num_part2);
		cudaMalloc((void**)&p2p_idx_in,sizeof(int_t)*num_part2);
		cudaMalloc((void**)&p2p_af,sizeof(int_t)*num_part2);
		cudaMalloc((void**)&p2p_idx,sizeof(int_t)*num_part2);

		// P2P Data Send Variable (Unsorting)
		cudaMalloc((void**)&send_P1[tid],sizeof(part1)*num_part2);
		cudaMalloc((void**)&send_P3[tid],sizeof(p2p_part3)*num_part2);

		// P2P Data Right, Left Send Variable (Sorting)
		cudaMalloc((void**)&send_rSP1[tid],sizeof(part1)*num_p2p);
		cudaMalloc((void**)&send_lSP1[tid],sizeof(part1)*num_p2p);
		cudaMalloc((void**)&send_rSP3[tid],sizeof(p2p_part3)*num_p2p);
		cudaMalloc((void**)&send_lSP3[tid],sizeof(p2p_part3)*num_p2p);

		// P2P Data Recieve Variable
		cudaMalloc((void**)&recv_P1[tid],sizeof(part1)*num_p2p);
		cudaMalloc((void**)&recv_P3[tid],sizeof(p2p_part3)*num_p2p);

		cudaMemset(p2p_af,0,sizeof(int_t)*num_part2);
		cudaMemset(p2p_idx,0,sizeof(int_t)*num_part2);
		cudaMemset(p2p_af_in,0,sizeof(int_t)*num_part2);
		cudaMemset(p2p_idx_in,0,sizeof(int_t)*num_part2);
		cudaMemset(send_P1[tid],0,sizeof(part1)*num_part2);
		cudaMemset(send_P3[tid],0,sizeof(p2p_part3)*num_part2);
		cudaMemset(send_rSP1[tid],0,sizeof(part1)*num_p2p);
		cudaMemset(send_lSP1[tid],0,sizeof(part1)*num_p2p);
		cudaMemset(send_rSP3[tid],0,sizeof(p2p_part3)*num_p2p);
		cudaMemset(send_lSP3[tid],0,sizeof(p2p_part3)*num_p2p);
		cudaMemset(recv_P1[tid],0,sizeof(part1)*num_p2p);
		cudaMemset(recv_P3[tid],0,sizeof(p2p_part3)*num_p2p);
	}


	//-------------------------------------------------------------------------------------------------
	// Device/GPU로 데이터 복사
	//-------------------------------------------------------------------------------------------------

	// Sovler 전역변수 Device로 복사
	cudaMemcpyToSymbol(k_vii,vii,sizeof(int_t)*vii_size);
	cudaMemcpyToSymbol(k_vif,vif,sizeof(Real)*vif_size);

	// 물성 Table 데이터 Device로 복사
	cudaMemcpyToSymbol(k_Tab_T,host_Tab_T,sizeof(Real)*table_size);
	cudaMemcpyToSymbol(k_Tab_h,host_Tab_h,sizeof(Real)*table_size);
	cudaMemcpyToSymbol(k_Tab_k,host_Tab_k,sizeof(Real)*table_size);
	cudaMemcpyToSymbol(k_Tab_vis,host_Tab_vis,sizeof(Real)*table_size);

	cudaMemcpyToSymbol(k_table_index,host_table_index,sizeof(int)*10);
	cudaMemcpyToSymbol(k_table_size,host_table_size,sizeof(int)*10);

	// Host 입자정보(HP1)를 분할하여(DHP1) Device로 복사(dev_P1)
	DHP1[tid]=(part1*)malloc(num_part2*sizeof(part1));
	memset(DHP1[tid],0,sizeof(part1)*num_part2);

	// 모든 입자를 더미로 초기화
	for(int i=0;i<num_part2;i++) DHP1[tid][i].i_type=3;

	// 입자 분할(HP1->DHP1) 및 입자 Type 설정(i_type, buffer_type)
	if(ngpu>1){
		c_initial_inner_outer_particle(HP1,DHP1[tid],tid);
		cudaMemcpy(dev_P1,DHP1[tid],num_part2*sizeof(part1),cudaMemcpyHostToDevice);
	}else{
		//c_initial_inner_outer_particle_single(HP1,DHP1[tid],tid);											// (CAUTION)
		c_initial_inner_outer_particle_Dispersion(HP1,DHP1[tid],tid);		
		cudaMemcpy(dev_P1,DHP1[tid],num_part2*sizeof(part1),cudaMemcpyHostToDevice);	// single gpu 이면 그냥 HP1을 device에 복사
	}
	pthread_barrier_wait(&barrier);

	if(tid==0){
		printf("\n-----------------------------------------------------------\n");
		printf("GPU Domain Division Success\n");
		printf("-----------------------------------------------------------\n\n");
	}



	//-------------------------------------------------------------------------------------------------
	// 화면 출력용 기타 변수들 정의 및 메모리 할당 (최대속도, 최대힘 등)
	//-------------------------------------------------------------------------------------------------

	// host
	Real *max_umag0,*max_rho0,*max_ftotal0;
	max_umag0=(Real*)malloc(sizeof(Real));
	max_rho0=(Real*)malloc(sizeof(Real));
	max_ftotal0=(Real*)malloc(sizeof(Real));
	max_umag0[0]=max_ftotal0[0]=max_rho0[0]=0.0;

	// device
	Real*max_rho,*max_umag,*max_ft,*d_max_umag0,*d_max_rho0,*d_max_ftotal0;
	cudaMalloc((void**)&max_rho,sizeof(Real)*num_part2);
	cudaMalloc((void**)&max_umag,sizeof(Real)*num_part2);
	cudaMalloc((void**)&max_ft,sizeof(Real)*num_part2);
	cudaMalloc((void**)&d_max_umag0,sizeof(Real));
	cudaMalloc((void**)&d_max_rho0,sizeof(Real));
	cudaMalloc((void**)&d_max_ftotal0,sizeof(Real));
	cudaMemset(max_umag,0,sizeof(Real)*num_part2);
	cudaMemset(max_rho,0,sizeof(Real)*num_part2);
	cudaMemset(max_ft,0,sizeof(Real)*num_part2);
	cudaMemset(d_max_umag0,0,sizeof(Real));
	cudaMemset(d_max_rho0,0,sizeof(Real));
	cudaMemset(d_max_ftotal0,0,sizeof(Real));


	//-------------------------------------------------------------------------------------------------
	// 정렬(Sorting)을 위한 CUB 라이브러리 변수 준비
	//-------------------------------------------------------------------------------------------------

	// Sorting & Max variable to use CUB Library
	void*dev_sort_storage=NULL;
	void*dev_max_storage=NULL;
	size_t sort_storage_bytes=0;
	size_t max_storage_bytes=0;

	// Determine Sorting & Maximum Value Setting for Total Particle Data
	cub::DeviceRadixSort::SortPairs(dev_sort_storage,sort_storage_bytes,g_idx_in,g_idx,p_idx_in,p_idx,num_part2);
	cub::DeviceReduce::Max(dev_max_storage,max_storage_bytes,max_umag,d_max_umag0,num_part2);
	cudaDeviceSynchronize();
	cudaMalloc((void**)&dev_sort_storage,sort_storage_bytes);
	cudaMalloc((void**)&dev_max_storage,max_storage_bytes);
	pthread_barrier_wait(&barrier);


	//-------------------------------------------------------------------------------------------------
	// 주변입자 검색(NNPS)을 위한 변수 준비: g_str, g_end, SP1, SP2, SP3
	//-------------------------------------------------------------------------------------------------
	dim3 b,t;
	t.x=256;

	// gpu간 데이터 교환용 변수를 더미로 설정(i_type=3)
	if(ngpu>1){
		b.x=(num_p2p-1)/t.x+1;
		init_Recv<<<b,t>>>(recv_P1[tid]);
		cudaDeviceSynchronize();
	}

	pthread_barrier_wait(&barrier);


	//-------------------------------------------------------------------------------------------------
	// 코드 메인
	//-------------------------------------------------------------------------------------------------

	// 초기상태 및 설정 출력
	if(tid==0){
		printf("-----------------------------------------------------------\n");
		printf("Input Summary: \n");
		printf("-----------------------------------------------------------\n");
		printf("	Total number of particles=%d\n",num_part);
		printf("	Device number of particles=%d\n",num_part2);
		printf("	P2P number of particles=%d\n",num_p2p);
		printf("	NI=%d,	NJ=%d,	NK=%d\n",NI,NJ,NK);
		printf("-----------------------------------------------------------\n\n");
		// Input Check
		printf("-----------------------------------------------------------\n");
		printf("Input Check: \n");
		printf("-----------------------------------------------------------\n");
		// check Domain Status
		printf("x min, max : %f %f\n",x_min,x_max);
		printf("y min, max : %f %f\n",y_min,y_max);
		printf("z min, max : %f %f\n",z_min,z_max);
		printf("Cell Size(dcell) %f\n",dcell);
		printf("Number of Cells Per a GPU in x-direction(calc_area) %d\n",calc_area);
		printf("-----------------------------------------------------------\n\n");
		// print out status
		printf("\n");
		printf("-----------------------------\n");
		printf("Start Simultion!!\n");
		printf("-----------------------------\n");
		printf("\n");
	}
	pthread_barrier_wait(&barrier);

	//-------------------------------------------------------------------------------------------------
	// 코드 메인
	//-------------------------------------------------------------------------------------------------

	t.x=128;
	b.x=(num_part2-1)/t.x+1;
	KERNEL_clc_TemptoEnthalpy<<<b,t>>>(dev_P1,dev_P2);
	cudaDeviceSynchronize();

	setsw(1);

	int meshsum = 0;

	while(1){

		if(ngpu==1){
			//	SOPHIA_single(g_idx,p_idx,g_idx_in,p_idx_in,g_str,g_end,dev_P1,dev_SP1,dev_P2,dev_SP2,dev_SP3,
			//							p2p_af_in,p2p_idx_in,p2p_af,p2p_idx,dev_sort_storage,&sort_storage_bytes,file_P1,tid);
			
			// SOPHIA_LDM(g_idx,p_idx,g_idx_in,p_idx_in,g_str,g_end,dev_P1,dev_SP1,dev_P2,dev_SP2,dev_SP3,
			// 	p2p_af_in,p2p_idx_in,p2p_af,p2p_idx,dev_sort_storage,&sort_storage_bytes,file_P1,tid,
			// 	dev_WAB, dev_pblh, num_u, num_v, num_w, num_t);

			// SOPHIA_LDM_2d_spray(g_idx,p_idx,g_idx_in,p_idx_in,g_str,g_end,dev_P1,dev_SP1,dev_P2,dev_SP2,dev_SP3,
			// 	p2p_af_in,p2p_idx_in,p2p_af,p2p_idx,dev_sort_storage,&sort_storage_bytes,file_P1,tid,host_mesh,device_mesh);
			
			SOPHIA_LDM_CFD(g_idx,p_idx,g_idx_in,p_idx_in,g_str,g_end,dev_P1,dev_SP1,dev_P2,dev_SP2,dev_SP3,
				p2p_af_in,p2p_idx_in,p2p_af,p2p_idx,dev_sort_storage,&sort_storage_bytes,file_P1,tid,dev_cfd,xmin,xmax,xspan,ymin,ymax,yspan,zmin,zmax,zspan,host_mesh,device_mesh,&meshsum,host_mesh_small);

		}

		
		// else{
		// 	SOPHIA_multi(g_idx,p_idx,g_idx_in,p_idx_in,g_str,g_end,dev_P1,dev_SP1,dev_P2,dev_SP2,dev_SP3,
		// 							p2p_af_in,p2p_idx_in,p2p_af,p2p_idx,dev_sort_storage,&sort_storage_bytes,file_P1,tid);
		// }


		//-------------------------------------------------------------------------------------------------
		// Time-step Control
		//-------------------------------------------------------------------------------------------------
		if(tid==0){

			// particle_releasing_Dispersion(HP1,DHP1[tid],tid,time,dt,time_end);	
			// cudaMemcpy(dev_P1,DHP1[tid],num_part2*sizeof(part1),cudaMemcpyHostToDevice);

			time=(double)time + dt;
			count++;

			//timestep is updated every 10 steps ------------ estimate new timestep (Goswami & Pajarola(2011))
			if((count%(freq_output/5))==0){

				t.x=128;
				b.x=(num_part2-1)/t.x+1;
				kernel_copy_max<<<b,t>>>(dev_P1,dev_SP3,max_rho,max_ft,max_umag);
				cudaDeviceSynchronize();

				// Find Max Velocity & Force using CUB - TID=0
				cub::DeviceReduce::Max(dev_max_storage,max_storage_bytes,max_umag,d_max_umag0,num_part2);
				cub::DeviceReduce::Max(dev_max_storage,max_storage_bytes,max_rho,d_max_rho0,num_part2);
				cub::DeviceReduce::Max(dev_max_storage,max_storage_bytes,max_ft,d_max_ftotal0,num_part2);
				cudaDeviceSynchronize();

				cudaMemcpy(max_umag0,d_max_umag0,sizeof(Real),cudaMemcpyDeviceToHost);
				cudaMemcpy(max_rho0,d_max_rho0,sizeof(Real),cudaMemcpyDeviceToHost);
				cudaMemcpy(max_ftotal0,d_max_ftotal0,sizeof(Real),cudaMemcpyDeviceToHost);

				printf("%d\t rho_max=%5.2f\tu_max=%5.4f\tftotal_max=%5.2f\n\n",count,max_rho0[0],max_umag0[0],max_ftotal0[0]);
			}

		}

		pthread_barrier_wait(&barrier);
		if(time>=time_end) break;

	}
	std::cout << std::endl;
	std::cout << "Total time for calculating(s): " << getsw(1) << std::endl;

	//-------------------------------------------------------------------------------------------------
	// ##. Save Restart File
	//-------------------------------------------------------------------------------------------------
/*
	if(ngpu==1) {
		part2*file_P2;
		part3*file_P3;

		file_P2=(part2*)malloc(sizeof(part2)*num_part2);
		memset(file_P2,0,sizeof(part2)*num_part2);

		file_P3=(part3*)malloc(sizeof(part3)*num_part2);
		memset(file_P3,0,sizeof(part3)*num_part2);

		cudaMemcpy(file_P1,dev_SP1,num_part2*sizeof(part1),cudaMemcpyDeviceToHost);
		cudaMemcpy(file_P2,dev_SP2,num_part2*sizeof(part2),cudaMemcpyDeviceToHost);
		cudaMemcpy(file_P3,dev_SP3,num_part2*sizeof(part3),cudaMemcpyDeviceToHost);

		save_restart(file_P1,file_P2,file_P3);

		free(file_P2);
		free(file_P3);
	}
	*/

	//-------------------------------------------------------------------------------------------------
	// ##. Memory Free
	//-------------------------------------------------------------------------------------------------
	free(file_P1);
	free(max_umag0);
	free(max_rho0);
	free(max_ftotal0);
	cudaFree(g_idx);
	cudaFree(p_idx);
	cudaFree(g_idx_in);
	cudaFree(p_idx_in);
	cudaFree(g_str);
	cudaFree(g_end);
	cudaFree(dev_P1);
	cudaFree(dev_SP1);
	cudaFree(dev_P2);
	cudaFree(dev_SP2);
	cudaFree(dev_SP3);
	cudaFree(max_umag);
	cudaFree(max_rho);
	cudaFree(max_ft);
	cudaFree(d_max_umag0);
	cudaFree(d_max_rho0);
	cudaFree(d_max_ftotal0);
	cudaFree(dev_sort_storage);
	cudaFree(dev_max_storage);

	if(ngpu>1){
		cudaFree(p2p_af);
		cudaFree(p2p_idx);
		cudaFree(p2p_af_in);
		cudaFree(p2p_idx_in);
		cudaFree(send_P1);
		cudaFree(send_P3);
		cudaFree(send_rSP1);
		cudaFree(send_lSP1);
		cudaFree(send_rSP3);
		cudaFree(send_lSP3);
		cudaFree(recv_P1);
		cudaFree(recv_P3);
	}

	cudaStreamDestroy(str1[tid]);
	cudaStreamDestroy(str2[tid]);
	pthread_barrier_wait(&barrier);

	// free(host_mesh);
	// cudaFree(device_mesh);

	//!!!
	//cudaFree(dev_WAB);
	//cudaFree(dev_pblh);
	//!!!

	return 0;
}
