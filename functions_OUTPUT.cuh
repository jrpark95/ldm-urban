
double cclssw[256],cclgsw[256];  // COtimers

////////////////////////////////////////////////////////////////////////
double setsw(int seq)
{
	struct timespec AA;
	clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&AA);
	cclssw[seq]=(double)AA.tv_sec+(double)AA.tv_nsec/1000000000.0;
	return(cclssw[seq]);
}
////////////////////////////////////////////////////////////////////////
double getsw(int seq)
{
	struct timespec AA;
	clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&AA);
	cclgsw[seq]=(double)AA.tv_sec+(double)AA.tv_nsec/1000000000.0-cclssw[seq];
	return(cclgsw[seq]);
}
////////////////////////////////////////////////////////////////////////
__global__ void kernel_copy_max(part1*P1,part3*P3,Real*mrho,Real*mft,Real*mu)
{
	uint_t i=threadIdx.x+blockIdx.x*blockDim.x;
	if(i>=k_num_part2) return;
	if(P1[i].p_type==0||P1[i].i_type>=i_type_crt){
		mu[i]=0;
		mrho[i]=0;
		mft[i]=0;
		return;
	}

	mu[i]=sqrt(P1[i].ux*P1[i].ux+P1[i].uy*P1[i].uy+P1[i].uz*P1[i].uz);
	mrho[i]=P1[i].rho;
	mft[i]=P3[i].ftotal;
}
////////////////////////////////////////////////////////////////////////
/*
void particle_check_results(uint_t tcount,int_t nop,part1*P1,part2*P2)
{
	char FileName_xyz[256];
	sprintf(FileName_xyz,"./result_check/check_result_dm%d\n.txt",tcount);
	FILE*outFile_xyz;

	int_t i;
	outFile_xyz=fopen(FileName_xyz,"w");
	fprintf(outFile_xyz,"x0   \ty0   \tz0   \tx   \ty   \tz   \tIc   \tJc   \tKc   \tux0   \tuy0   \tuz0   \tux   \tuy   \tuz   \tn \tflt_s \trho \tp \n");

	for(i=0;i<nop;i++){
		fprintf(outFile_xyz,"%f\t%f\t%f\t%f\t%f\t%f\t%f\t%f\t%f\t%f\t%f\t%f\t%d\t%f\t%f\n",
												P2[i].x0,P2[i].y0,P2[i].z0,P1[i].x,P1[i].y,P1[i].z,
												P2[i].ux0,P2[i].uy0,P2[i].uz0,P1[i].ux,P1[i].uy,P1[i].uz,P1[i].flt_s,
												P1[i].rho,P1[i].pres);
		/*
	}
	fclose(outFile_xyz);
}
*/
////////////////////////////////////////////////////////////////////////
void save_plot_boundary_vtk(int_t*vii,part1*P1){
	// number_of_boundaries - number of fluid particles
	int_t i;
	char FileName_vtk[256];
	//Filename: It should be series of frame numbers(nameXXX.vtk) for the sake of auto-reading in PARAVIEW.
	strcpy(FileName_vtk,"./plotdata/boundary.vtk");
	FILE*outFile_vtk;

	//If the file already exists,its contents are discarded and create the new one.
	outFile_vtk=fopen(FileName_vtk,"w");

	fprintf(outFile_vtk,"# vtk DataFile Version 3.0\n");							// version & identifier: it must be shown.(ver 1.0/2.0/3.0)
	fprintf(outFile_vtk,"Print out results in vtk format\n");					// header: description of file,it never exceeds 256 characters
	fprintf(outFile_vtk,"ASCII\n");																		// format of data (ACSII / BINARY)
	fprintf(outFile_vtk,"DATASET POLYDATA\n");												// define DATASET format: 'POLYDATA' is proper to represent SPH particles

	//Define SPH particles---------------------------------------------------------------
	fprintf(outFile_vtk,"POINTS\t%d\tfloat\n",number_of_boundaries);	// define particles position as POINTS

	// print out (x,y,z) coordinates of particles
	for(i=0;i<num_part;i++){
		if(P1[i].p_type==0) fprintf(outFile_vtk,"%f\t%f\t%f\n",P1[i].x,P1[i].y,P1[i].z);
	}

	// define point coordinate as a particle position
	fprintf(outFile_vtk,"VERTICES\t%d\t%d\n",number_of_boundaries,2*number_of_boundaries);
	for(i=0;i<num_part;i++){
		// 1: POINT �� data ���� ������ 1�� / i: POINT�� index (������ numbering�� ���� �ǹ�)
		if(P1[i].p_type==0) fprintf(outFile_vtk,"1\t%d\n",i);
	}

	//Write data -------------------------------------------------------------------------
	//declare each point has its own data
	fprintf(outFile_vtk,"POINT_DATA\t%d\n",number_of_boundaries);

	fclose(outFile_vtk);
}
////////////////////////////////////////////////////////////////////////
void save_plot_fluid_vtk(part1*P1)
{
	int_t i,nop;
	nop=num_part;

	int_t Nparticle=nop;									// number of fluid particles

	// Filename: It should be series of frame numbers(nameXXX.vtk) for the sake of auto-reading in PARAVIEW.
	char FileName_vtk[256];
	sprintf(FileName_vtk,"./plotdata/fluid_%dstp.vtk",count);
	// If the file already exists,its contents are discarded and create the new one.
	FILE*outFile_vtk;
	outFile_vtk=fopen(FileName_vtk,"w");

	fprintf(outFile_vtk,"# vtk DataFile Version 3.0\n");					// version & identifier: it must be shown.(ver 1.0/2.0/3.0)
	fprintf(outFile_vtk,"Print out results in vtk format\n");			// header: description of file,it never exceeds 256 characters
	fprintf(outFile_vtk,"ASCII\n");																// format of data (ACSII / BINARY)
	fprintf(outFile_vtk,"DATASET POLYDATA\n");										// define DATASET format: 'POLYDATA' is proper to represent SPH particles

	//Define SPH particles---------------------------------------------------------------
	fprintf(outFile_vtk,"POINTS\t%d\tfloat\n",Nparticle);					// define particles position as POINTS
	// print out (x,y,z) coordinates of particles
	for(i=0;i<nop;i++) fprintf(outFile_vtk,"%f\t%f\t%f\t\n",P1[i].x,P1[i].y,P1[i].z);

	// define point coordinate as a particle position
	fprintf(outFile_vtk,"VERTICES\t%d\t%d\n",Nparticle,2*Nparticle);
	for(i=0;i<nop;i++) fprintf(outFile_vtk,"1\t%d\n",i);

	//Write data -------------------------------------------------------------------------
	// declare each point has its own data
	fprintf(outFile_vtk,"POINT_DATA\t%d\n",Nparticle);

	// all the data of particles are FieldData except 'index' ( 3: declare number of property data )
	fprintf(outFile_vtk,"FIELD FieldData\t3\n");

	// temperature
	fprintf(outFile_vtk,"temperature\t1\t%d\tfloat\n",Nparticle);
	for(i=0;i<nop;i++){
			fprintf(outFile_vtk,"%f\n",P1[i].temp);
	}
	// pressure
	fprintf(outFile_vtk,"pressure\t1\t%d\tfloat\n",Nparticle);
	for(i=0;i<nop;i++){
			fprintf(outFile_vtk,"%f\n",P1[i].pres);
	}
	// p_type
	fprintf(outFile_vtk,"p-type\t1\t%d\tfloat\n",Nparticle);
	for(i=0;i<nop;i++){
			fprintf(outFile_vtk,"%d\n",P1[i].p_type);
	}
	/*// mass
	fprintf(outFile_vtk,"p_type\t1\t%d\tfloat\n",Nparticle);
	for(i=0;i<nop;i++){
			fprintf(outFile_vtk,"%d\n",P1[i].p_type);
	}
	//*/
	/*// print out density
	fprintf(outFile_vtk,"density_norm\t1\t%d\tfloat\n",Nparticle);
	for(i=0;i<nop;i++){
			fprintf(outFile_vtk,"%f\n",P1[i].rho/P2[i].rho_ref);
	}
	//*/
	/*// volume
	fprintf(outFile_vtk,"rho_ref\t1\t%d\tfloat\n",Nparticle);
	for(i=0;i<nop;i++){
			fprintf(outFile_vtk,"%f\n",P2[i].rho_ref);
	}
	//*/

	fclose(outFile_vtk);
}
////////////////////////////////////////////////////////////////////////
void save_plot_fluid_vtk2(part1*P1)
{
	int_t i,nop;
	nop=num_part2;

	int_t Nparticle=nop;									// number of fluid particles

	// Filename: It should be series of frame numbers(nameXXX.vtk) for the sake of auto-reading in PARAVIEW.
	char FileName_vtk[256];
	sprintf(FileName_vtk,"./plotdata/fluid_%dstp.vtk",count);
	// If the file already exists,its contents are discarded and create the new one.
	FILE*outFile_vtk;
	outFile_vtk=fopen(FileName_vtk,"w");

	fprintf(outFile_vtk,"# vtk DataFile Version 3.0\n");					// version & identifier: it must be shown.(ver 1.0/2.0/3.0)
	fprintf(outFile_vtk,"Print out results in vtk format\n");			// header: description of file,it never exceeds 256 characters
	fprintf(outFile_vtk,"ASCII\n");																// format of data (ACSII / BINARY)
	fprintf(outFile_vtk,"DATASET POLYDATA\n");										// define DATASET format: 'POLYDATA' is proper to represent SPH particles

	//Define SPH particles---------------------------------------------------------------
	fprintf(outFile_vtk,"POINTS\t%d\tfloat\n",Nparticle);					// define particles position as POINTS
	// print out (x,y,z) coordinates of particles
	for(i=0;i<nop;i++) fprintf(outFile_vtk,"%f\t%f\t%f\t\n",P1[i].x,P1[i].y,P1[i].z);

	// define point coordinate as a particle position
	//*
	fprintf(outFile_vtk,"VERTICES\t%d\t%d\n",Nparticle,2*Nparticle);
	for(i=0;i<nop;i++){fprintf(outFile_vtk,"1\t%d\n",i);}
	//*/
	//Write data -------------------------------------------------------------------------
	// declare each point has its own data
	fprintf(outFile_vtk,"POINT_DATA\t%d\n",Nparticle);

	// all the data of particles are FieldData except 'index' ( 3: declare number of property data )
	fprintf(outFile_vtk,"FIELD FieldData\t1\n");

	// p_type
	//fprintf(outFile_vtk,"p-type\t1\t%d\tfloat\n",Nparticle);
	//for(i=0;i<nop;i++) fprintf(outFile_vtk,"%d\n",P1[i].p_type);

	fprintf(outFile_vtk,"pressure\t1\t%d\tfloat\n",Nparticle);
	for(i=0;i<nop;i++) fprintf(outFile_vtk,"%f\n",P1[i].pres);

	fclose(outFile_vtk);
}
////////////////////////////////////////////////////////////////////////
void save_plot_fluid_vtk2_multi(part1*P1,int tid)
{
	int_t i,nop;
	nop=num_part2;

	//int_t Nparticle=nop;									// number of fluid particles
	//*
	int_t Nparticle=0;									// number of fluid particles
	for(i=0;i<nop;i++) if(P1[i].i_type==1) Nparticle++;

	printf("%d test Particle %d\n",tid,Nparticle);
	//*/

	// Filename: It should be series of frame numbers(nameXXX.vtk) for the sake of auto-reading in PARAVIEW.
	char FileName_vtk[256];
	sprintf(FileName_vtk,"./plotdata/fluid_%dstp-%d.vtk",count,tid);
	// If the file already exists,its contents are discarded and create the new one.
	FILE*outFile_vtk;
	outFile_vtk=fopen(FileName_vtk,"w");
	/*
	fprintf(outFile_vtk,"# vtk DataFile Version 3.0\n");					// version & identifier: it must be shown.(ver 1.0/2.0/3.0)
	fprintf(outFile_vtk,"Print out results in vtk format\n");			// header: description of file,it never exceeds 256 characters
	fprintf(outFile_vtk,"ASCII\n");																// format of data (ACSII / BINARY)
	fprintf(outFile_vtk,"DATASET POLYDATA\n");										// define DATASET format: 'POLYDATA' is proper to represent SPH particles
	//*/
	//Define SPH particles---------------------------------------------------------------
	//fprintf(outFile_vtk,"POINTS\t%d\tfloat\n",Nparticle);					// define particles position as POINTS
	fprintf(outFile_vtk,"%d\n",Nparticle);					// define particles position as POINTS
	// print out (x,y,z) coordinates of particles
	for(i=0;i<nop;i++) if(P1[i].i_type==1) fprintf(outFile_vtk,"%f\t%f\t%f\t\n",P1[i].x,P1[i].y,P1[i].z);
	//for(i=0;i<nop;i++) fprintf(outFile_vtk,"%f\t%f\t%f\t\n",P1[i].x,P1[i].y,P1[i].z);

	// define point coordinate as a particle position
	/*
	fprintf(outFile_vtk,"VERTICES\t%d\t%d\n",Nparticle,2*Nparticle);
	int vert=0;
	for(i=0;i<nop;i++){
		//fprintf(outFile_vtk,"1\t%d\n",i);
		//*
		if(P1[i].i_type!=0){
			vert++;
			fprintf(outFile_vtk,"1\t%d\n",vert);
		}
		///
	}
	//*/
	//Write data -------------------------------------------------------------------------
	// declare each point has its own data
	fprintf(outFile_vtk,"POINT_DATA\t%d\n",Nparticle);

	// all the data of particles are FieldData except 'index' ( 3: declare number of property data )
	fprintf(outFile_vtk,"FIELD FieldData\t1\n");

	/*// temperature
	fprintf(outFile_vtk,"temperature\t1\t%d\tfloat\n",Nparticle);
	for(i=0;i<nop;i++){
			fprintf(outFile_vtk,"%f\n",P1[i].temp);
	}
	//*/
	/*// pressure
	fprintf(outFile_vtk,"pressure\t1\t%d\tfloat\n",Nparticle);
	for(i=0;i<nop;i++){
			fprintf(outFile_vtk,"%f\n",P1[i].pres);
	}
	//*/
	// p_type
	fprintf(outFile_vtk,"p-type\t1\t%d\tfloat\n",Nparticle);
	for(i=0;i<nop;i++){
			if(P1[i].i_type==1) fprintf(outFile_vtk,"%d\n",P1[i].p_type);
			//fprintf(outFile_vtk,"%d\n",P1[i].p_type);
	}


	fclose(outFile_vtk);
}
////////////////////////////////////////////////////////////////////////
float FloatSwap( float f )
{
   union
   {
      float f;
      unsigned char b[4];
      //unsigned char b[8];
   } dat1,dat2;

   dat1.f=f;
   dat2.b[0]=dat1.b[3];
   dat2.b[1]=dat1.b[2];
   dat2.b[2]=dat1.b[1];
   dat2.b[3]=dat1.b[0];
	 /*
   dat2.b[0]=dat1.b[7];
   dat2.b[1]=dat1.b[6];
   dat2.b[2]=dat1.b[5];
   dat2.b[3]=dat1.b[4];
   dat2.b[4]=dat1.b[3];
   dat2.b[5]=dat1.b[2];
   dat2.b[6]=dat1.b[1];
   dat2.b[7]=dat1.b[0];
	 //*/

   return dat2.f;
}
////////////////////////////////////////////////////////////////////////
int IntSwap( int d )
{
   union
   {
      int d;
      unsigned char b[4];
      //unsigned char b[8];
   } dat1,dat2;

   dat1.d=d;
   dat2.b[0]=dat1.b[3];
   dat2.b[1]=dat1.b[2];
   dat2.b[2]=dat1.b[1];
   dat2.b[3]=dat1.b[0];
	 /*
   dat2.b[0]=dat1.b[7];
   dat2.b[1]=dat1.b[6];
   dat2.b[2]=dat1.b[5];
   dat2.b[3]=dat1.b[4];
   dat2.b[4]=dat1.b[3];
   dat2.b[5]=dat1.b[2];
   dat2.b[6]=dat1.b[1];
   dat2.b[7]=dat1.b[0];
	 //*/
   return dat2.d;
}


////////////////////////////////////////////////////////////////////////
void save_plot_fluid_vtk_bin_test(part1*P1)
{
	int_t i,nop;
	nop=num_part2;
	// int_t Nparticle=0;
	int_t Nparticle1=0,Nparticle2=0;
	for(i=0;i<nop;i++){
		if(P1[i].p_type==1){
			Nparticle1++;
		}else if(P1[i].p_type==2){
			Nparticle2++;
		}
	}
	float val;
	int valt;

	char FileName_vtk1[256],FileName_vtk2[256];
	sprintf(FileName_vtk1,"./plotdata/poolfluid_%dstp.vtk",count);
	sprintf(FileName_vtk2,"./plotdata/jetfluid_%dstp.vtk",count);
	FILE*outFile_vtk1,*outFile_vtk2;
	outFile_vtk1=fopen(FileName_vtk1,"w");
	outFile_vtk2=fopen(FileName_vtk2,"w");

	fprintf(outFile_vtk1,"# vtk DataFile Version 3.0\n");
	fprintf(outFile_vtk1,"Print out results in vtk format\n");
	fprintf(outFile_vtk1,"BINARY\n");
	fprintf(outFile_vtk1,"DATASET POLYDATA\n");

	fprintf(outFile_vtk2,"# vtk DataFile Version 3.0\n");
	fprintf(outFile_vtk2,"Print out results in vtk format\n");
	fprintf(outFile_vtk2,"BINARY\n");
	fprintf(outFile_vtk2,"DATASET POLYDATA\n");

	//Define SPH particles---------------------------------------------------------------
	fprintf(outFile_vtk1,"POINTS\t%d\tfloat\n",Nparticle1);
	fprintf(outFile_vtk2,"POINTS\t%d\tfloat\n",Nparticle2);
	for(i=0;i<nop;i++){
		if(P1[i].p_type==1){
			val=FloatSwap(P1[i].x);
			fwrite((void*)&val,sizeof(float),1,outFile_vtk1);
			val=FloatSwap(P1[i].y);
			fwrite((void*)&val,sizeof(float),1,outFile_vtk1);
			val=FloatSwap(P1[i].z);
			fwrite((void*)&val,sizeof(float),1,outFile_vtk1);
		}else if(P1[i].p_type==2){
			val=FloatSwap(P1[i].x);
			fwrite((void*)&val,sizeof(float),1,outFile_vtk2);
			val=FloatSwap(P1[i].y);
			fwrite((void*)&val,sizeof(float),1,outFile_vtk2);
			val=FloatSwap(P1[i].z);
			fwrite((void*)&val,sizeof(float),1,outFile_vtk2);
		}
	}

	fprintf(outFile_vtk1,"POINT_DATA\t%d\n",Nparticle1);
	fprintf(outFile_vtk1,"FIELD FieldData\t1\n");
	fprintf(outFile_vtk2,"POINT_DATA\t%d\n",Nparticle2);
	fprintf(outFile_vtk2,"FIELD FieldData\t1\n");

	fprintf(outFile_vtk1,"pressure\t1\t%d\tfloat\n",Nparticle1);
	fprintf(outFile_vtk2,"pressure\t1\t%d\tfloat\n",Nparticle2);
	for(i=0;i<nop;i++){
		if(P1[i].p_type==1){
			val=FloatSwap(P1[i].pres);
			fwrite((void*)&val,sizeof(float),1,outFile_vtk1);
		}else if(P1[i].p_type==2){
			val=FloatSwap(P1[i].pres);
			fwrite((void*)&val,sizeof(float),1,outFile_vtk2);
		}
	}
	fclose(outFile_vtk1);
	fclose(outFile_vtk2);
}
////////////////////////////////////////////////////////////////////////
void save_plot_fluid_vtk_bin(part1*P1)
{
	int_t i,nop;//,nob;
	nop=num_part2;
	// nob=number_of_boundaries;
	int_t Nparticle=0;							// number of fluid particles (x>0.00) for 3D PGSFR calculation
	//for(i=0;i<nop;i++) if(P1[i].x>0) Nparticle++;

	for(i=0;i<nop;i++) if((P1[i].i_type==1)||(P1[i].i_type==2)) Nparticle++;
	printf("test Particle %d\n",Nparticle);

	float val;
	int valt;

	// Filename: It should be series of frame numbers(nameXXX.vtk) for the sake of auto-reading in PARAVIEW.
	char FileName_vtk[256];
	sprintf(FileName_vtk,"./plotdata/fluid_%dstp.vtk",count);
	// If the file already exists,its contents are discarded and create the new one.
	FILE*outFile_vtk;
	outFile_vtk=fopen(FileName_vtk,"w");

	fprintf(outFile_vtk,"# vtk DataFile Version 3.0\n");					// version & identifier: it must be shown.(ver 1.0/2.0/3.0)
	fprintf(outFile_vtk,"Print out results in vtk format\n");			// header: description of file,it never exceeds 256 characters
	fprintf(outFile_vtk,"BINARY\n");														// format of data (ACSII / BINARY)
	fprintf(outFile_vtk,"DATASET POLYDATA\n");										// define DATASET format: 'POLYDATA' is proper to represent SPH particles

	//Define SPH particles---------------------------------------------------------------
	fprintf(outFile_vtk,"POINTS\t%d\tfloat\n",Nparticle);					// define particles position as POINTS
	for(i=0;i<nop;i++){							// print out (x,y,z) coordinates of particles
		//if(P1[i].x>0){
		if((P1[i].i_type==1)||(P1[i].i_type==2)){
			val=FloatSwap(P1[i].x);
			fwrite((void*)&val,sizeof(float),1,outFile_vtk);
			val=FloatSwap(P1[i].y);
			fwrite((void*)&val,sizeof(float),1,outFile_vtk);
			val=FloatSwap(P1[i].z);
			fwrite((void*)&val,sizeof(float),1,outFile_vtk);
		}
	}

	fprintf(outFile_vtk,"POINT_DATA\t%d\n",Nparticle);

	fprintf(outFile_vtk,"FIELD FieldData\t2\n");


	fprintf(outFile_vtk,"buffer_type\t1\t%d\tint\n",Nparticle);
	for(i=0;i<nop;i++){
		//if(P1[i].x>0){
		if((P1[i].i_type==1)||(P1[i].i_type==2)){
			valt=IntSwap(P1[i].buffer_type);
			fwrite((void*)&valt,sizeof(int),1,outFile_vtk);
		}
	}

	fprintf(outFile_vtk,"uz\t1\t%d\tfloat\n",Nparticle);
	for(i=0;i<nop;i++){
		//if(P1[i].x>0){
		// if((P1[i].p_type==2)|(P1[i].p_type==9)){
		if((P1[i].i_type==1)||(P1[i].i_type==2)){
			val=FloatSwap(P1[i].uz);
			fwrite((void*)&val,sizeof(float),1,outFile_vtk);
		}
	}

	fclose(outFile_vtk);
}
////////////////////////////////////////////////////////////////////////
void save_plot_fluid_vtk_bin2(part1*P1)
{
	int_t i,nop;
	nop=num_part2;
	// int_t Nparticle=nop;									// number of fluid particles
	int_t Nparticle=0;									// number of fluid particles
	for(i=0;i<nop;i++){
		if(P1[i].p_type==1) Nparticle++;
	}
	// printf("%d test Particle %d\n",tid,Nparticle);

	float val;
	int valt;

	// Filename: It should be series of frame numbers(nameXXX.vtk) for the sake of auto-reading in PARAVIEW.
	// If the file already exists, its contents are discarded and create the new one.
	char FileName_vtk[256];
	// sprintf(FileName_vtk,"./plotdata/fluid_%dstp.vtk",count);
	sprintf(FileName_vtk,"./plotdata/fluid_%dstp.ply",count);
	// sprintf(FileName_vtk,"./plotdata/fluid_%dstp-%d.vtk",count,tid);
	FILE*outFile_vtk;

	outFile_vtk=fopen(FileName_vtk,"w");
	fprintf(outFile_vtk,"ply\n");
	fprintf(outFile_vtk,"format ascii 1.0\n");					// version & identifier: it must be shown.(ver 1.0/2.0/3.0)
	fprintf(outFile_vtk,"comment made by S.H.Park\n");			// header: description of file, it never exceeds 256 characters
	fprintf(outFile_vtk,"comment test for water jet\n");
	fprintf(outFile_vtk,"element vertex %d\n", Nparticle);
	fprintf(outFile_vtk,"property float x\n");
	fprintf(outFile_vtk,"property float y\n");
	fprintf(outFile_vtk,"property float z\n");
	fprintf(outFile_vtk,"property float intensity\n");
	fprintf(outFile_vtk,"property uchar diffuse_red\n");
	fprintf(outFile_vtk,"property uchar diffuse_green\n");
	fprintf(outFile_vtk,"property uchar diffuse_blue\n");
	fprintf(outFile_vtk,"end_header\n");

	//Define SPH particles---------------------------------------------------------------
	// fprintf(outFile_vtk,"POINTS\t%d\tfloat\n",Nparticle);					// define particles position as POINTS
	for (int_t i = 0; i < nop; i++)							// print out (x,y,z) coordinates of particles
	{
		if (P1[i].p_type==1){
			// val = FloatSwap(P1[i].x);
			// fwrite((void*)&val, sizeof(float), 1, outFile_vtk);
			// val = FloatSwap(P1[i].y);
			// fwrite((void*)&val, sizeof(float), 1, outFile_vtk);
			// val = FloatSwap(P1[i].z);
			// fwrite((void*)&val, sizeof(float), 1, outFile_vtk);
			// val=FloatSwap(1);
			// fwrite((void*)&val, sizeof(float), 1, outFile_vtk);
			// valt=IntSwap(255);
			// fwrite((void*)&valt, sizeof(int), 1, outFile_vtk);
			// valt=IntSwap(243);
			// fwrite((void*)&valt, sizeof(int), 1, outFile_vtk);
			// valt=IntSwap(245);
			// fwrite((void*)&valt, sizeof(int), 1, outFile_vtk);
			// fprintf(outFile_vtk,"\n");
			fprintf(outFile_vtk,"%f\t%f\t%f\t1 255 243 245\n",P1[i].x,P1[i].y,P1[i].z);
		}
	}
	// fclose(outFile_vtk);
	// outFile_vtk=fopen(FileName_vtk,"a+");

	// for (int_t i = 0; i < nop; i++)							// print out (x,y,z) coordinates of particles
	// {
	// 	if (P1[i].i_type!=0){
	// 		valt = IntSwap(P1[i].p_type);
	// 		fwrite((void*)&valt, sizeof(int), 1, outFile_vtk);
	// 	}
	// }
	fclose(outFile_vtk);
}
////////////////////////////////////////////////////////////////////////
void save_plot_fluid_vtk_bin3_test(part1*P1,int tid)
{
	int_t i,nop;
	nop=num_part2;
	// int_t Nparticle=nop;									// number of fluid particles
	int_t Nparticle1=0,Nparticle2=0;									// number of fluid particles
	for(i=0;i<nop;i++){
		if(P1[i].i_type==0||P1[i].i_type==1){
			if(P1[i].p_type==1){
				Nparticle1++;
			}else if(P1[i].p_type==2){
				Nparticle2++;
			}
		}
	}

	//printf("%d Pool Particle %d\n",tid,Nparticle1);
	//printf("%d Jet Particle %d\n",tid,Nparticle2);
	float val;
	int valt;

	// Filename: It should be series of frame numbers(nameXXX.vtk) for the sake of auto-reading in PARAVIEW.
	// If the file already exists,its contents are discarded and create the new one.
	char FileName_vtk1[256],FileName_vtk2[256];
	// sprintf(FileName_vtk,"./plotdata/fluid_%dstp.vtk",count);
	sprintf(FileName_vtk1,"./plotdata/poolfluid_%dstp-%d.vtk",count,tid);
	sprintf(FileName_vtk2,"./plotdata/jetfluid_%dstp-%d.vtk",count,tid);
	FILE*outFile_vtk1,*outFile_vtk2;

	outFile_vtk1=fopen(FileName_vtk1,"w");
	outFile_vtk2=fopen(FileName_vtk2,"w");

	fprintf(outFile_vtk1,"%d\n",Nparticle1);
	fprintf(outFile_vtk2,"%d\n",Nparticle2);
	//Define SPH particles---------------------------------------------------------------
	// fprintf(outFile_vtk,"POINTS\t%d\tfloat\n",Nparticle);					// define particles position as POINTS
	for (i=0; i < nop; i++){						// print out (x,y,z) coordinates of particles
		if(P1[i].i_type==0||P1[i].i_type==1){
			if(P1[i].p_type==1){
				val=FloatSwap(P1[i].x);
				fwrite((void*)&val,sizeof(float),1,outFile_vtk1);
				val=FloatSwap(P1[i].y);
				fwrite((void*)&val,sizeof(float),1,outFile_vtk1);
				val=FloatSwap(P1[i].z);
				fwrite((void*)&val,sizeof(float),1,outFile_vtk1);
			}else if(P1[i].p_type==2){
				val=FloatSwap(P1[i].x);
				fwrite((void*)&val,sizeof(float),1,outFile_vtk2);
				val=FloatSwap(P1[i].y);
				fwrite((void*)&val,sizeof(float),1,outFile_vtk2);
				val=FloatSwap(P1[i].z);
				fwrite((void*)&val,sizeof(float),1,outFile_vtk2);
			}
		}
	}

	for (i=0; i < nop; i++){							// print out (x,y,z) coordinates of particles
		if(P1[i].i_type==0||P1[i].i_type==1){
			if(P1[i].p_type==1){
				val=FloatSwap(P1[i].pres);
				fwrite((void*)&val,sizeof(float),1,outFile_vtk1);
			}else if(P1[i].p_type==2){
				val=FloatSwap(P1[i].pres);
				fwrite((void*)&val,sizeof(float),1,outFile_vtk2);
			}
		}
	}
	// for (i=0; i < nop; i++)							// print out (x,y,z) coordinates of particles
	// {
	// 	if(P1[i].i_type==1){
	// 		val=FloatSwap(P1[i].rho);
	// 		fwrite((void*)&val,sizeof(float),1,outFile_vtk);
	// 	}
	// }
	fclose(outFile_vtk1);
	fclose(outFile_vtk2);
}
////////////////////////////////////////////////////////////////////////
void save_plot_fluid_vtk_bin3(part1*P1,int tid)
{
	int_t i,nop;
	nop=num_part2;
	// int_t Nparticle=nop;									// number of fluid particles
	int_t Nparticle=0;									// number of fluid particles
	for(i=0;i<nop;i++) if(P1[i].i_type!=3) Nparticle++;
	printf("%d test Particle %d\n",tid,Nparticle);

	//*
	float val;
	//int valt;


	// Filename: It should be series of frame numbers(nameXXX.vtk) for the sake of auto-reading in PARAVIEW.
	// If the file already exists,its contents are discarded and create the new one.
	char FileName_vtk[256];
	// sprintf(FileName_vtk,"./plotdata/fluid_%dstp.vtk",count);
	sprintf(FileName_vtk,"./plotdata/fluid_%dstp-%d.vtk",count,tid);
	FILE*outFile_vtk;

	outFile_vtk=fopen(FileName_vtk,"w");

	fprintf(outFile_vtk,"# vtk DataFile Version 3.0\n");					// version & identifier: it must be shown.(ver 1.0/2.0/3.0)
	fprintf(outFile_vtk,"Print out results in vtk format\n");			// header: description of file,it never exceeds 256 characters
	fprintf(outFile_vtk,"BINARY\n");														// format of data (ACSII / BINARY)
	fprintf(outFile_vtk,"DATASET POLYDATA\n");										// define DATASET format: 'POLYDATA' is proper to represent SPH particles
	fprintf(outFile_vtk,"POINTS\t%d\tfloat\n",Nparticle);

	// fprintf(outFile_vtk,"%d\n",Nparticle);
	//Define SPH particles---------------------------------------------------------------
	// fprintf(outFile_vtk,"POINTS\t%d\tfloat\n",Nparticle);					// define particles position as POINTS
	for (i=0; i < nop; i++)							// print out (x,y,z) coordinates of particles
	{
		if(P1[i].i_type!=3){
			val=FloatSwap(P1[i].x);
			fwrite((void*)&val,sizeof(float),1,outFile_vtk);
			val=FloatSwap(P1[i].y);
			fwrite((void*)&val,sizeof(float),1,outFile_vtk);
			val=FloatSwap(P1[i].z);
			fwrite((void*)&val,sizeof(float),1,outFile_vtk);
		}
	}

	// fprintf(outFile_vtk,"POINT_DATA\t%d\n",Nparticle);
	// fprintf(outFile_vtk,"FIELD FieldData\t2\n");

	// for (i=0; i < nop; i++)							// print out (x,y,z) coordinates of particles
	// {
	// 	if(P1[i].i_type==1){
	// 		val=FloatSwap(P1[i].pres);
	// 		fwrite((void*)&val,sizeof(float),1,outFile_vtk);
	// 	}
	// }
	// for (i=0; i < nop; i++)							// print out (x,y,z) coordinates of particles
	// {
	// 	if(P1[i].i_type==1){
	// 		val=FloatSwap(P1[i].rho);
	// 		fwrite((void*)&val,sizeof(float),1,outFile_vtk);
	// 	}
	// }
	fclose(outFile_vtk);
	//*/
}
////////////////////////////////////////////////////////////////////////
//S.H.Park
void save_restart(part1*P1,part2*P2,part3*P3)
{
	int_t i,nop;//,nob;
	nop=num_part;
	//int_t Nparticle=nop;									// number of fluid particles

	// Filename: It should be series of frame numbers(nameXXX.vtk) for the sake of auto-reading in PARAVIEW.
	char FileName[256];
	sprintf(FileName,"./plotdata/restart.txt");
	// If the file already exists,its contents are discarded and create the new one.
	FILE*outFile;
	outFile=fopen(FileName,"w");

	fprintf(outFile,"1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 20 21 22 23 24 25\n");					// version & identifier: it must be shown.(ver 1.0/2.0/3.0)

	//Write data -------------------------------------------------------------------------
	for(i=0;i<nop;i++){
			fprintf(outFile,"%f\t%f\t%f\t",P1[i].x,P1[i].y,P1[i].z);
			fprintf(outFile,"%f\t%f\t%f\t",P1[i].ux,P1[i].uy,P1[i].uz);
			fprintf(outFile,"%f\t%d\t%f\t",P1[i].m,P1[i].p_type,P1[i].h);
			fprintf(outFile,"%f\t%f\t%f\t",P1[i].temp,P1[i].pres,P1[i].rho);
			fprintf(outFile,"%f\t%f\t%f\t",P2[i].rho_ref,P3[i].ftotal,P1[i].concn);	//check f_total
			fprintf(outFile,"%f\t%f\t%d\t",P3[i].cc,P3[i].vis_t,P1[i].ct_boundary);
			//fprintf(outFile,"%f\t%f\t%d\t%d\t",P3[i].cc,P3[i].vis_t,P1[i].ct_boundary,P3[i].hf_boundary);
			fprintf(outFile,"%f\t%f\t%f\t%f\t%f\t%f\n",P3[i].lbl_surf,P3[i].drho,P3[i].denthalpy,P3[i].dconcn,P1[i].k_turb,P1[i].e_turb);
	}

	fclose(outFile);
}
////////////////////////////////////////////////////////////////////////

////////////////////////////////////////////////////////////////////////
void save_vtk_bin_single(part1*P1)
{
	int_t i,nop;//,nob;
	nop=num_part2;
	// nob=number_of_boundaries;
	int_t Nparticle=0;							// number of fluid particles (x>0.00) for 3D PGSFR calculation
	//for(i=0;i<nop;i++) if(P1[i].x>0) Nparticle++;

	for(i=0;i<nop;i++) if((P1[i].i_type==1)||(P1[i].i_type==3)) Nparticle++;
	printf("Number of Particles = %d\n\n",Nparticle);

	float val;
	int valt;

	// Filename: It should be series of frame numbers(nameXXX.vtk) for the sake of auto-reading in PARAVIEW.
	char FileName_vtk[256];
	sprintf(FileName_vtk,"./plotdata/fluid_%dstp.vtk",count);
	// If the file already exists,its contents are discarded and create the new one.
	FILE*outFile_vtk;
	outFile_vtk=fopen(FileName_vtk,"w");

	fprintf(outFile_vtk,"# vtk DataFile Version 3.0\n");					// version & identifier: it must be shown.(ver 1.0/2.0/3.0)
	fprintf(outFile_vtk,"Print out results in vtk format\n");			// header: description of file,it never exceeds 256 characters
	fprintf(outFile_vtk,"BINARY\n");														// format of data (ACSII / BINARY)
	fprintf(outFile_vtk,"DATASET POLYDATA\n");										// define DATASET format: 'POLYDATA' is proper to represent SPH particles

	//Define SPH particles---------------------------------------------------------------
	fprintf(outFile_vtk,"POINTS\t%d\tfloat\n",Nparticle);					// define particles position as POINTS

	Real phi, lambda;
	Real sphx, sphy, sphz;

	for(i=0;i<nop;i++){							// print out (x,y,z) coordinates of particles
		//if(P1[i].x>0){
		if((P1[i].i_type==1)||(P1[i].i_type==3)){

			// lambda = -P1[i].y*PI/180-PI/2;
			// phi = P1[i].x*PI/180;
			// sphy = cos(phi)*cos(lambda);
			// sphx = cos(phi)*sin(lambda);
			// sphz = sin(phi);
			// val=FloatSwap(sphx);
			// fwrite((void*)&val,sizeof(float),1,outFile_vtk);
			// val=FloatSwap(sphy);
			// fwrite((void*)&val,sizeof(float),1,outFile_vtk);
			// val=FloatSwap(sphz);
			// fwrite((void*)&val,sizeof(float),1,outFile_vtk);


			val=FloatSwap(P1[i].x);
			fwrite((void*)&val,sizeof(float),1,outFile_vtk);
			val=FloatSwap(P1[i].y);
			fwrite((void*)&val,sizeof(float),1,outFile_vtk);
			val=FloatSwap(P1[i].z);
			fwrite((void*)&val,sizeof(float),1,outFile_vtk);



		}
		// if((P1[i].i_type==1)||(P1[i].i_type==2)){
		// 	val=FloatSwap(P1[i].x);
		// 	fwrite((void*)&val,sizeof(float),1,outFile_vtk);
		// 	val=FloatSwap(P1[i].y);
		// 	fwrite((void*)&val,sizeof(float),1,outFile_vtk);
		// 	val=FloatSwap(P1[i].z);
		// 	fwrite((void*)&val,sizeof(float),1,outFile_vtk);
		// }

	}

	fprintf(outFile_vtk,"POINT_DATA\t%d\n",Nparticle);

	fprintf(outFile_vtk,"FIELD FieldData\t%d\n",num_plot_data);

	for (int ccount=0;ccount<num_plot_data;ccount++)
	{
		char data_label[20];
		strcpy(data_label,plot_data[ccount]);

		if (!strncmp(data_label,"velocity",4)) {
			fprintf(outFile_vtk,"velocity\t3\t%d\tfloat\n",Nparticle);
			for(i=0;i<nop;i++){
			   //if(P1[i].x>0){
			   // if((P1[i].p_type==2)|(P1[i].p_type==9)){
			   if((P1[i].i_type==1)||(P1[i].i_type==3)){
				  val=FloatSwap(P1[i].uxr);
				  fwrite((void*)&val,sizeof(float),1,outFile_vtk);
				  val=FloatSwap(P1[i].uyr);
				  fwrite((void*)&val,sizeof(float),1,outFile_vtk);
				  val=FloatSwap(P1[i].uzr);
				  fwrite((void*)&val,sizeof(float),1,outFile_vtk);
			   }
			}
		 }

		// buffer_type
		if (!strncmp(data_label,"buffer_type",3)) {
			fprintf(outFile_vtk,"buffer_type\t1\t%d\tint\n",Nparticle);
			for(i=0;i<nop;i++){
				//if(P1[i].x>0){
				if((P1[i].i_type==1)||(P1[i].i_type==3)){
					valt=IntSwap(P1[i].buffer_type);
					fwrite((void*)&valt,sizeof(int),1,outFile_vtk);
				}
			}
		}

		// i_type
		if (!strncmp(data_label,"i_type",3)) {
			fprintf(outFile_vtk,"i_type\t1\t%d\tint\n",Nparticle);
			for(i=0;i<nop;i++){
				//if(P1[i].x>0){
				if((P1[i].i_type==1)||(P1[i].i_type==3)){
					valt=IntSwap(P1[i].i_type);
					fwrite((void*)&valt,sizeof(int),1,outFile_vtk);
				}
			}
		}

		// p_type
		if (!strncmp(data_label,"p_type",3)) {
			fprintf(outFile_vtk,"p_type\t1\t%d\tint\n",Nparticle);
			for(i=0;i<nop;i++){
				//if(P1[i].x>0){
				if((P1[i].i_type==1)||(P1[i].i_type==2)){
					valt=IntSwap(P1[i].p_type);
					fwrite((void*)&valt,sizeof(int),1,outFile_vtk);
				}
			}
		}

		// density
		if (!strncmp(data_label,"rho",3)) {
			fprintf(outFile_vtk,"rho\t1\t%d\tfloat\n",Nparticle);
			for(i=0;i<nop;i++){
				//if(P1[i].x>0){
				// if((P1[i].p_type==2)|(P1[i].p_type==9)){
				if((P1[i].i_type==1)||(P1[i].i_type==2)){
					val=FloatSwap(P1[i].rho);
					fwrite((void*)&val,sizeof(float),1,outFile_vtk);
				}
			}
		}

		// ux
		if (!strncmp(data_label,"ux",2)) {
			fprintf(outFile_vtk,"ux\t1\t%d\tfloat\n",Nparticle);
			for(i=0;i<nop;i++){
				//if(P1[i].x>0){
				// if((P1[i].p_type==2)|(P1[i].p_type==9)){
				if((P1[i].i_type==1)||(P1[i].i_type==2)){
					val=FloatSwap(P1[i].ux);
					fwrite((void*)&val,sizeof(float),1,outFile_vtk);
				}
			}
		}

		// uy
		if (!strncmp(data_label,"uy",3)) {
			fprintf(outFile_vtk,"uy\t1\t%d\tfloat\n",Nparticle);
			for(i=0;i<nop;i++){
				//if(P1[i].x>0){
				// if((P1[i].p_type==2)|(P1[i].p_type==9)){
				if((P1[i].i_type==1)||(P1[i].i_type==2)){
					val=FloatSwap(P1[i].uy);
					fwrite((void*)&val,sizeof(float),1,outFile_vtk);
				}
			}
		}

		// uz
		if (!strncmp(data_label,"uz",3)) {
			fprintf(outFile_vtk,"uz\t1\t%d\tfloat\n",Nparticle);
			for(i=0;i<nop;i++){
				//if(P1[i].x>0){
				// if((P1[i].p_type==2)|(P1[i].p_type==9)){
				if((P1[i].i_type==1)||(P1[i].i_type==2)){
					val=FloatSwap(P1[i].uz);
					fwrite((void*)&val,sizeof(float),1,outFile_vtk);
				}
			}
		}

		// pressure
		if (!strncmp(data_label,"pressure",3)) {
			fprintf(outFile_vtk,"pressure\t1\t%d\tfloat\n",Nparticle);
			for(i=0;i<nop;i++){
				//if(P1[i].x>0){
				// if((P1[i].p_type==2)|(P1[i].p_type==9)){
				if((P1[i].i_type==1)||(P1[i].i_type==2)){
					val=FloatSwap(P1[i].pres);
					fwrite((void*)&val,sizeof(float),1,outFile_vtk);
				}
			}
		}

		// temp
		if (!strncmp(data_label,"temp",3)) {
			fprintf(outFile_vtk,"temp\t1\t%d\tfloat\n",Nparticle);
			for(i=0;i<nop;i++){
				//if(P1[i].x>0){
				// if((P1[i].p_type==2)|(P1[i].p_type==9)){
				if((P1[i].i_type==1)||(P1[i].i_type==2)){
					val=FloatSwap(P1[i].temp);
					fwrite((void*)&val,sizeof(float),1,outFile_vtk);
				}
			}
		}

		// flt_s
		if (!strncmp(data_label,"flt_s",3)) {
			fprintf(outFile_vtk,"flt_s\t1\t%d\tfloat\n",Nparticle);
			for(i=0;i<nop;i++){
				//if(P1[i].x>0){
				// if((P1[i].p_type==2)|(P1[i].p_type==9)){
				if((P1[i].i_type==1)||(P1[i].i_type==2)){
					val=FloatSwap(P1[i].flt_s);
					fwrite((void*)&val,sizeof(float),1,outFile_vtk);
				}
			}
		}

		// concn
		if (!strncmp(data_label,"concn",3)) {
			fprintf(outFile_vtk,"concn\t1\t%d\tfloat\n",Nparticle);
			for(i=0;i<nop;i++){
				//if(P1[i].x>0){
				// if((P1[i].p_type==2)|(P1[i].p_type==9)){
				if((P1[i].i_type==1)||(P1[i].i_type==2)){
					val=FloatSwap(P1[i].concn);
					fwrite((void*)&val,sizeof(float),1,outFile_vtk);
				}
			}
		}

		if (!strncmp(data_label,"fx_cylinder",3)) {
			fprintf(outFile_vtk,"fx_cylinder\t1\t%d\tfloat\n",Nparticle);
			for(i=0;i<nop;i++){
				//if(P1[i].x>0){
				// if((P1[i].p_type==2)|(P1[i].p_type==9)){
				if((P1[i].i_type==1)||(P1[i].i_type==2)){
					val=FloatSwap(P1[i].fx_cylinder);
					fwrite((void*)&val,sizeof(float),1,outFile_vtk);
				}
			}
		}
		
		if (!strncmp(data_label,"fy_cylinder",3)) {
			fprintf(outFile_vtk,"fy_cylinder\t1\t%d\tfloat\n",Nparticle);
			for(i=0;i<nop;i++){
				//if(P1[i].x>0){
				// if((P1[i].p_type==2)|(P1[i].p_type==9)){
				if((P1[i].i_type==1)||(P1[i].i_type==2)){
					val=FloatSwap(P1[i].fy_cylinder);
					fwrite((void*)&val,sizeof(float),1,outFile_vtk);
				}
			}
		}

		if (!strncmp(data_label,"xwind",3)) {
			fprintf(outFile_vtk,"xwind\t1\t%d\tfloat\n",Nparticle);
			for(i=0;i<nop;i++){
				//if(P1[i].x>0){
				// if((P1[i].p_type==2)|(P1[i].p_type==9)){
				if((P1[i].i_type==1)||(P1[i].i_type==3)){
					val=FloatSwap(P1[i].xwind);
					fwrite((void*)&val,sizeof(float),1,outFile_vtk);
				}
			}
		}

		if (!strncmp(data_label,"ywind",3)) {
			fprintf(outFile_vtk,"ywind\t1\t%d\tfloat\n",Nparticle);
			for(i=0;i<nop;i++){
				//if(P1[i].x>0){
				// if((P1[i].p_type==2)|(P1[i].p_type==9)){
				if((P1[i].i_type==1)||(P1[i].i_type==3)){
					val=FloatSwap(P1[i].ywind);
					fwrite((void*)&val,sizeof(float),1,outFile_vtk);
				}
			}
		}

		if (!strncmp(data_label,"yplus",3)) {
			fprintf(outFile_vtk,"yplus\t1\t%d\tfloat\n",Nparticle);
			for(i=0;i<nop;i++){
				//if(P1[i].x>0){
				// if((P1[i].p_type==2)|(P1[i].p_type==9)){
				if((P1[i].i_type==1)||(P1[i].i_type==2)){
					val=FloatSwap(P1[i].yplus);
					fwrite((void*)&val,sizeof(float),1,outFile_vtk);
				}
			}
		}

		if (!strncmp(data_label,"Tscale",3)) {
			fprintf(outFile_vtk,"Tscale\t1\t%d\tfloat\n",Nparticle);
			for(i=0;i<nop;i++){
				//if(P1[i].x>0){
				// if((P1[i].p_type==2)|(P1[i].p_type==9)){
				if((P1[i].i_type==1)||(P1[i].i_type==2)){
					val=FloatSwap(P1[i].Tscale);
					fwrite((void*)&val,sizeof(float),1,outFile_vtk);
				}
			}
		}

		if (!strncmp(data_label,"Sigvel",3)) {
			fprintf(outFile_vtk,"Sigvel\t1\t%d\tfloat\n",Nparticle);
			for(i=0;i<nop;i++){
				//if(P1[i].x>0){
				// if((P1[i].p_type==2)|(P1[i].p_type==9)){
				if((P1[i].i_type==1)||(P1[i].i_type==3)){
					val=FloatSwap(P1[i].Sigvel);
					fwrite((void*)&val,sizeof(float),1,outFile_vtk);
				}
			}
		}

		if (!strncmp(data_label,"k_turb",3)) {
			fprintf(outFile_vtk,"k_turb\t1\t%d\tfloat\n",Nparticle);
			for(i=0;i<nop;i++){
				//if(P1[i].x>0){
				// if((P1[i].p_type==2)|(P1[i].p_type==9)){
				if((P1[i].i_type==1)||(P1[i].i_type==3)){
					val=FloatSwap(P1[i].k_turb);
					fwrite((void*)&val,sizeof(float),1,outFile_vtk);
				}
			}
		}

		if (!strncmp(data_label,"e_turb",3)) {
			fprintf(outFile_vtk,"e_turb\t1\t%d\tfloat\n",Nparticle);
			for(i=0;i<nop;i++){
				//if(P1[i].x>0){
				// if((P1[i].p_type==2)|(P1[i].p_type==9)){
				if((P1[i].i_type==1)||(P1[i].i_type==3)){
					val=FloatSwap(P1[i].e_turb);
					fwrite((void*)&val,sizeof(float),1,outFile_vtk);
				}
			}
		}
		
	}



	fclose(outFile_vtk);
}

void save_plot_mesh_2D(mesh*mesh, int numx, int numy)
{
	int_t i,nop;//,nob;
	nop=numy*numx*9;
	// nob=number_of_boundaries;
	int_t Nparticle=numy*numx*9;							// number of fluid particles (x>0.00) for 3D PGSFR calculation
	//for(i=0;i<nop;i++) if(P1[i].x>0) Nparticle++;

	float val;


	// Filename: It should be series of frame numbers(nameXXX.vtk) for the sake of auto-reading in PARAVIEW.
	char FileName_vtk[256];
	sprintf(FileName_vtk,"./interpolation/mesh_2D_%dstp.vtk",count);
	// If the file already exists,its contents are discarded and create the new one.
	FILE*outFile_vtk;
	outFile_vtk=fopen(FileName_vtk,"w");

	fprintf(outFile_vtk,"# vtk DataFile Version 3.0\n");					// version & identifier: it must be shown.(ver 1.0/2.0/3.0)
	fprintf(outFile_vtk,"Print out results in vtk format\n");			// header: description of file,it never exceeds 256 characters
	//fprintf(outFile_vtk,"ASCII\n");														// format of data (ACSII / BINARY)
	fprintf(outFile_vtk,"BINARY\n");
	fprintf(outFile_vtk,"DATASET STRUCTURED_GRID\n");										// define DATASET format: 'POLYDATA' is proper to represent SPH particles
	fprintf(outFile_vtk,"DIMENSIONS %d %d %d\n",numx*3,numy*3,1);

	//Define SPH particles---------------------------------------------------------------
	fprintf(outFile_vtk,"POINTS\t%d\tfloat\n",Nparticle);					// define particles position as POINTS
	for(i=0;i<nop;i++){							// print out (x,y,z) coordinates of particles

		//printf("i = %d\n", i);
		val=FloatSwap(mesh[i].x);
		fwrite((void*)&val,sizeof(float),1,outFile_vtk);
		val=FloatSwap(mesh[i].y);
		fwrite((void*)&val,sizeof(float),1,outFile_vtk);
		val=FloatSwap(0.0);
		fwrite((void*)&val,sizeof(float),1,outFile_vtk);
		
	}

	// host_mesh[meshidx].x = i*sizeofgrid + sizeofgrid/2;
	// host_mesh[meshidx].y = j*sizeofgrid + sizeofgrid/2 -50000;

	//for(i=0;i<nop;i++) fprintf(outFile_vtk,"%f\t%f\t%f\t\n",(mesh[i].x-2500)/5000,(mesh[i].y+50000-2500)/5000,0.0);

	fprintf(outFile_vtk,"POINT_DATA\t%d\n",Nparticle);

	fprintf(outFile_vtk,"SCALARS\tdensity\tfloat\n");
	fprintf(outFile_vtk,"LOOKUP_TABLE default\n");
	for (i=0; i < nop; i++)							// print out (x,y,z) coordinates of particles
	{

		val=FloatSwap(log(double(mesh[i].partnum)));
		fwrite((void*)&val,sizeof(float),1,outFile_vtk);

	}
	//for(i=0;i<nop;i++) fprintf(outFile_vtk,"%f\n",mesh[i].partnum);

	
	fclose(outFile_vtk);
}

void save_plot_mesh_3D(mesh*mesh, int numx, int numy, int numz)
{
	int_t i,nop;//,nob;
	nop=numz*numy*numx*27;
	// nob=number_of_boundaries;
	int_t Nparticle=numz*numy*numx*27;							// number of fluid particles (x>0.00) for 3D PGSFR calculation
	//for(i=0;i<nop;i++) if(P1[i].x>0) Nparticle++;

	float val;


	// Filename: It should be series of frame numbers(nameXXX.vtk) for the sake of auto-reading in PARAVIEW.
	char FileName_vtk[256];
	sprintf(FileName_vtk,"./interpolation/mesh_3D_%dstp.vtk",count);
	// If the file already exists,its contents are discarded and create the new one.
	FILE*outFile_vtk;
	outFile_vtk=fopen(FileName_vtk,"w");

	fprintf(outFile_vtk,"# vtk DataFile Version 3.0\n");					// version & identifier: it must be shown.(ver 1.0/2.0/3.0)
	fprintf(outFile_vtk,"Print out results in vtk format\n");			// header: description of file,it never exceeds 256 characters
	//fprintf(outFile_vtk,"ASCII\n");														// format of data (ACSII / BINARY)
	fprintf(outFile_vtk,"BINARY\n");
	fprintf(outFile_vtk,"DATASET STRUCTURED_GRID\n");										// define DATASET format: 'POLYDATA' is proper to represent SPH particles
	fprintf(outFile_vtk,"DIMENSIONS %d %d %d\n",numx*3,numy*3,numz*3);

	//Define SPH particles---------------------------------------------------------------
	fprintf(outFile_vtk,"POINTS\t%d\tfloat\n",Nparticle);					// define particles position as POINTS
	for(i=0;i<nop;i++){							// print out (x,y,z) coordinates of particles

		//printf("i = %d\n", i);
		val=FloatSwap(mesh[i].x);
		fwrite((void*)&val,sizeof(float),1,outFile_vtk);
		val=FloatSwap(mesh[i].y);
		fwrite((void*)&val,sizeof(float),1,outFile_vtk);
		val=FloatSwap(mesh[i].z);
		fwrite((void*)&val,sizeof(float),1,outFile_vtk);
		
	}

	// host_mesh[meshidx].x = i*sizeofgrid + sizeofgrid/2;
	// host_mesh[meshidx].y = j*sizeofgrid + sizeofgrid/2 -50000;

	//for(i=0;i<nop;i++) fprintf(outFile_vtk,"%f\t%f\t%f\t\n",(mesh[i].x-2500)/5000,(mesh[i].y+50000-2500)/5000,0.0);

	fprintf(outFile_vtk,"POINT_DATA\t%d\n",Nparticle);
	fprintf(outFile_vtk,"SCALARS\tdensity\tfloat\n");
	fprintf(outFile_vtk,"LOOKUP_TABLE default\n");
	for (i=0; i < nop; i++)							// print out (x,y,z) coordinates of particles
	{
		val=FloatSwap(mesh[i].partnum);
		fwrite((void*)&val,sizeof(float),1,outFile_vtk);
	}
	//for(i=0;i<nop;i++) fprintf(outFile_vtk,"%f\n",mesh[i].partnum);

	
	fclose(outFile_vtk);
}

void save_plot_mesh_3D2(mesh*mesh, int numx, int numy, int numz)
{
	int_t i,nop;
	nop=numz*numy*numx*27;

	float val;
	char FileName_vtk[256];
	sprintf(FileName_vtk,"./interpolations/mesh_3D_%dstp.vtk",count);
	FILE*outFile_vtk;
	outFile_vtk=fopen(FileName_vtk,"w");

	fprintf(outFile_vtk,"# vtk DataFile Version 5.1\n");					// version & identifier: it must be shown.(ver 1.0/2.0/3.0)
	fprintf(outFile_vtk,"LSM Particle number data for NVIDIA IndeX\n");			// header: description of file,it never exceeds 256 characters
	fprintf(outFile_vtk,"BINARY\n");
	fprintf(outFile_vtk,"DATASET STRUCTURED_POINTS\n");										// define DATASET format: 'POLYDATA' is proper to represent SPH particles
	fprintf(outFile_vtk,"DIMENSIONS %d %d %d\n",numx*3,numy*3,numz*3);
	fprintf(outFile_vtk,"SPACING %f %f %f\n", 0.003, 0.003, 0.003);
	fprintf(outFile_vtk,"ORIGIN %f %f %f\n", 0, 0, 0);

	fprintf(outFile_vtk,"POINT_DATA\t%d\n",nop);
	fprintf(outFile_vtk,"SCALARS\tnumber_density\tfloat\n");
	fprintf(outFile_vtk,"LOOKUP_TABLE default\n");
	for (i=0; i < nop; i++)							// print out (x,y,z) coordinates of particles
	{
		val=FloatSwap((double(mesh[i].partnum)));
		fwrite((void*)&val,sizeof(float),1,outFile_vtk);
	}

	fclose(outFile_vtk);
}



void save_num_density(mesh*mesh, int numx, int numy)
{

	int val;
	char FileName_vtk[256];
	sprintf(FileName_vtk,"./interpolation/num_density_%dstp.txt",count);
	
	FILE*outFile_vtk;
	outFile_vtk=fopen(FileName_vtk,"wt");

	for(int i=0;i<numx;i++){	
		fprintf(outFile_vtk,"%d\t",i);
		for(int j=0;j<numy;j++){
			fprintf(outFile_vtk,"%f\t",mesh[j*numx+i].partnum);
		}						
		fprintf(outFile_vtk,"\n");	
	}

	fclose(outFile_vtk);
}

void save_num_density_3D(mesh*mesh, int numx, int numy, int numz)
{

	int val;
	char FileName_vtk[256];
	sprintf(FileName_vtk,"./interpolation/num_density_%dstp.txt",count);
	
	FILE*outFile_vtk;
	outFile_vtk=fopen(FileName_vtk,"wt");

	for(int i=0;i<numx;i++){	
		//fprintf(outFile_vtk,"%d\t",i);
		for(int j=0;j<numy;j++){
			for(int k=0;k<numz;k++){
				fprintf(outFile_vtk,"%f\t",mesh[j*numx*numz+i*numz+k].partnum);
			}
			fprintf(outFile_vtk,"\n");	
		}						
		fprintf(outFile_vtk,"\n");	
	}

	fclose(outFile_vtk);
}

// void save_CFD_density(mesh*mesh, int numx, int numy)
// {

// 	int val;
// 	char FileName_vtk[256];
// 	sprintf(FileName_vtk,"./interpolation/numdensity_%dstp.txt",count);
	
// 	FILE*outFile_vtk;
// 	outFile_vtk=fopen(FileName_vtk,"wt");

// 	for(int i=0;i<numx;i++){	
// 		for(int j=0;j<numy;j++){
// 			fprintf(outFile_vtk,"%f\t",host_mesh[j*numx+i].partnum);
// 		}	
// 		fprintf(outFile_vtk,"\n");						
// 	}

// 	fclose(outFile_vtk);
// }

void save_graph(double* cavg, double* cmax, int numx)
{

	int val;
	char FileName_vtk[256];
	sprintf(FileName_vtk,"./interpolation/avgmax.txt");
	
	FILE*outFile_vtk;
	outFile_vtk=fopen(FileName_vtk,"wt");
	fprintf(outFile_vtk,"AVG\tMAX\n");
	for(int i=0;i<numx*3;i++){	
		fprintf(outFile_vtk,"%d\t",i);
		fprintf(outFile_vtk,"%f\t%f",cavg[i],cmax[i]);					
		fprintf(outFile_vtk,"\n");	
	}

	fclose(outFile_vtk);
}

void save_num_density1(mesh*mesh, int numx, int numy)
{

	int val;
	char FileName_vtk[256];
	sprintf(FileName_vtk,"./interpolation/num_density1_%dstp.txt",count);
	
	FILE*outFile_vtk;
	outFile_vtk=fopen(FileName_vtk,"wt");

	for(int i=0;i<numx;i++){	
		fprintf(outFile_vtk,"%d\t",i);
		for(int j=0;j<numy;j++){
			fprintf(outFile_vtk,"%f\t",mesh[j*numx+i].partnum);
		}						
		fprintf(outFile_vtk,"\n");	
	}

	fclose(outFile_vtk);
}
