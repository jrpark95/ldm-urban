
#define NUM_OF_DATA_TYPE_WSF 29  //18
#define NUM_OF_DATA_TYPE_WAB 6
//#define MAX_INDEX_OF_SIGMA 10

#define MINX 30
#define MAXX 45
#define MINY 125
#define MAXY 165
#define XCEN 37.5
#define YCEN 127.0

#define DEBUG_DTYPE 0
#define DEBUG_WDATA 0
#define DEBUG_LCOUNT 0
#define DEBUG_SIG2Z 0

#define DEBUG_RI 0 // Richardson number
#define DEBUG_Sp 0 // Stability parameter
#define DEBUG_K 0 // Mixing coefficient

#define DEBUG_DENSITY 0
#define DEBUG_SIG 0
#define DEBUG_pblh 0

#define GRIDSIZE 1 //0.25*(2*PI*6378135)/360

#define GFS 0
#define DEBUG_MEMSET 0
#define SIZ 0.01
#define IS3D 1

#define Rdigit 2 // minimal digit of max

//////////////////////////////////////////////////////////////////////
//	< GFS >
//
//	[Surface or single level data]
//	PRSS   (hPa)		surface pressure
//	MSLE   (hPa)		mean sea level pressure
//	UMOF   (N / m2)     u - component of momentum flux
//	VMOF   (N / m2)     v - component of momentum flux
//	TPP6   (m)			precipitation, 6 hr accumulation
//	SHTF   (W / m2)     sensible heat net flux
//	DSWF   (W / m2)     downward short wave radiation flux
//	SPH2   (kg / kg)    specific humidity at 2 meters AGL
//	U10M   (m / s)      u wind component at 2 meters AGL
//	V10M   (m / s)      v wind conponent at 2 meters AGL
//	T02M   (K)			temperature at 2 meters AGL
//	TCLD   (%)			total cloud cover
//	PBLH   (m)			planetary boundary layer height
//	LHTF   (W / m2)     latent heat net flux
//	USTR   (m / s)      friction velocity
//	RGHS   (m)			surface roughness
//	PTRO   (hPa)		pressure at the tropopause
//	SHGT   (m)			surface height
//
//	[3 - dimensional data]
//	TEMP   (K)			temperature
//	UWND   (m / s)		u wind component
//	VWND   (m / s)		v wind component
//	WWND   (hPa / h)	w wind component
//	RELH   (%)			relative humidity
//	PRES   (hPa)		pressure
//
//////////////////////////////////////////////////////////////////////

//////////////////////////////////////////////////////////////////////
//	< GDAS >
//
//	[Surface or single level data]
//	PRSS   (hPa)		surface pressure
//	MSLE   (hPa)		mean sea level pressure
//	UMOF   (N / m2)     u - component of momentum flux
//	VMOF   (N / m2)     v - component of momentum flux
//	TPP6   (m)			precipitation, 6 hr accumulation
//	SHTF   (W / m2)     sensible heat net flux
//	DSWF   (W / m2)     downward short wave radiation flux
//	RH2M   (%)    		Relative Humidity at 2m AGL
//	U10M   (m / s)      u wind component at 2 meters AGL
//	V10M   (m / s)      v wind conponent at 2 meters AGL
//	T02M   (K)			temperature at 2 meters AGL
//	TCLD   (%)			total cloud cover
//	PBLH   (m)			planetary boundary layer height
//	LHTF   (W / m2)     latent heat net flux
//	CAPE   (J/kg)      	Convective available potential energy
//	CINH   (J/kg)		Convective inhibition
//	TMPS   (K)			Temperature at surface
//	SHGT   (gpm*)		Geopotential height
//
//	[3 - dimensional data]
//	TEMP   (K)			temperature
//	UWND   (m / s)		u wind component
//	VWND   (m / s)		v wind component
//	WWND   (hPa / h)	w wind component
//	RELH   (%)			relative humidity
//	PRES   (hPa)		pressure
//
//////////////////////////////////////////////////////////////////////


void read_init_mdata(FILE* fd) {

	int end;
	char inputString[100];
	char ch;
	int count;

	count = 0;

	while (1) {
		end = fscanf(fd, "%s", &inputString);
		if (strcmp(inputString, "099INDX") == 0) break;
		if (count > 100 || feof(fd)) break;
		count++;
	}

	fgets(inputString, sizeof(inputString), fd);
	//printf("%c\n", inputString);
	//printf("INIT\n");

	//for (int n = 0; n < 3; n++)
	//	end = fscanf(fd, "%s", &inputString);

	//ch = fgetc(fd);
}


void read_prop_mdata(FILE* fd, int* t_info, int* s_idx, char* d_type) {

	int end;
	char inputString[100];
	char char1, char2, ch;
	char* string1 = (char*)malloc(2*sizeof(char));

	for (int i = 0; i < 4; i++) {
		char1 = fgetc(fd);
		char2 = fgetc(fd);

		string1[0] = char1;
		string1[1] = char2;

		t_info[i] = atoi(string1);
	}

	ch = fgetc(fd);
	ch = fgetc(fd);

	char1 = fgetc(fd);
	char2 = fgetc(fd);

	string1[0] = char1;
	string1[1] = char2;

	*s_idx = atoi(string1)-1;

	ch = fgetc(fd);
	ch = fgetc(fd);

	end = fscanf(fd, "%s", &inputString);
	strcpy(d_type, inputString);
	if(DEBUG_DTYPE) printf("DATA TYPE: %s\n", d_type);

	fgets(inputString, sizeof(inputString), fd);
}

/*
void read_meteorological_data(windab* WAB, windsf* WSF, int num_u, int num_v, int num_w, int num_t)
{
	char* debug;
	scanf("%s",debug);

	float X0 = 126.5;
	float Y0 = 37.0;
	float resolution = 0.25;

	float centerX = 127.0;
	float centerY = 37.5;

	// // DIMENSION SETTING
	// int num_u = 5;
	// int num_v = 5;
	// int num_w = 10;
	// int num_t = 4;

	// int num_wind_surface = num_u * num_v * num_t;
	// int num_wind_above = num_u * num_v * num_w * num_t;

	// windab**** WAB = (windab****)malloc(num_u * sizeof(windab***));
	// for (int nx = 0; nx < num_u; nx++) {
	// 	WAB[nx] = (windab***)malloc(num_v * sizeof(windab**));
	// 	for (int ny = 0; ny < num_v; ny++) {
	// 		WAB[nx][ny] = (windab**)malloc(num_w * sizeof(windab*));
	// 		for (int nz = 0; nz < num_w; nz++) {
	// 			WAB[nx][ny][nz] = (windab*)malloc(num_t * sizeof(windab));
	// 			for (int nt = 0; nt < num_t; nt++)
	// 				memset(&WAB[nx][ny][nz][nt], 0, sizeof(windab));
	// 		}
	// 	}
	// }

	// windsf*** WSF = (windsf***)malloc(num_u * sizeof(windsf**));
	// for (int nx = 0; nx < num_u; nx++) {
	// 	WSF[nx] = (windsf**)malloc(num_v * sizeof(windsf*));
	// 	for (int ny = 0; ny < num_v; ny++) {
	// 		WSF[nx][ny] = (windsf*)malloc(num_t * sizeof(windsf));
	// 		for (int nt = 0; nt < num_t; nt++)
	// 			memset(&WSF[nx][ny][nt], 0, sizeof(windsf));
	// 	}
	// }

	// if (DEBUG_MEMSET) {
	// 	for (int nx = 0; nx < num_u; nx++)
	// 		for (int ny = 0; ny < num_v; ny++)
	// 			for (int nz = 0; nz < num_w; nz++)
	// 				for (int nt = 0; nt < num_t; nt++) {
	// 					printf("WAB[%d][%d][%d][%d].TEMP = %f\n", nx, ny, nz, nt, WAB[nx][ny][nz][nt].TEMP);
	// 					printf("WAB[%d][%d][%d][%d].RELH = %f\n", nx, ny, nz, nt, WAB[nx][ny][nz][nt].RELH);
	// 					printf("WAB[%d][%d][%d][%d].PRES = %f\n", nx, ny, nz, nt, WAB[nx][ny][nz][nt].PRES);
	// 					printf("WAB[%d][%d][%d][%d].UWND = %f\n", nx, ny, nz, nt, WAB[nx][ny][nz][nt].UWND);
	// 					printf("WAB[%d][%d][%d][%d].VWND = %f\n", nx, ny, nz, nt, WAB[nx][ny][nz][nt].VWND);
	// 					printf("WAB[%d][%d][%d][%d].WWND = %f\n", nx, ny, nz, nt, WAB[nx][ny][nz][nt].WWND);
	// 				}
	// }

	//printf("/// SIZE = %d\n", sizeof(windab*));
	//printf("/// SIZE = %d\n", sizeof(WAB[0]));
	//printf("/// SIZE = %d\n", sizeof(WAB[0][0]));
	//printf("/// SIZE = %d\n", sizeof(WAB[0][0][0]));
	//printf("/// SIZE = %d\n", sizeof(WAB[0][0][0][0]));

	char ch;
	char FileName[128];
	char inputString[1000];

	sprintf(FileName, "./input/mdata20.txt");

	FILE* fd;
	fd = fopen(FileName, "r");
	int end;

	int time_info[4]; //	YY, MM, DD, TT
	int xidx, yidx, sigma_idx;
	char* data_type = (char*)malloc(4*sizeof(char));

	int loopcount = 0;
	int sigmacount = 0;
	int timecount = 0;

	while (timecount < num_t) {

		//system("Pause");
		read_init_mdata(fd);
		//scanf("%s",debug);
		//read_prop(fd, time_info, &sigma_idx, data_type);

		///////////////////////
		// READ SURFACE DATA //
		///////////////////////

		while (loopcount < NUM_OF_DATA_TYPE_WSF) {
			//system("Pause");
			//printf("%p\n", &sigma_idx);
			read_prop_mdata(fd, time_info, &sigma_idx, data_type);
			time_info[3] /= 3;

			if (strcmp(data_type, "PRSS") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					WSF[xidx][yidx][time_info[3]].PRSS = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[xidx][yidx][time_info[3]].PRSS);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "MSLE") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					WSF[xidx][yidx][time_info[3]].MSLE = atof(inputString);
					if (DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[xidx][yidx][time_info[3]].MSLE);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "UMOF") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					WSF[xidx][yidx][time_info[3]].UMOF = atof(inputString);
					if (DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[xidx][yidx][time_info[3]].UMOF);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "VMOF") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					WSF[xidx][yidx][time_info[3]].VMOF = atof(inputString);
					if (DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[xidx][yidx][time_info[3]].VMOF);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "TPP6") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					WSF[xidx][yidx][time_info[3]].TPP6 = atof(inputString);
					if (DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[xidx][yidx][time_info[3]].TPP6);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "SHTF") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					WSF[xidx][yidx][time_info[3]].SHTF = atof(inputString);
					if (DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[xidx][yidx][time_info[3]].SHTF);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "DSWF") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					WSF[xidx][yidx][time_info[3]].DSWF = atof(inputString);
					if (DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[xidx][yidx][time_info[3]].DSWF);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "SPH2") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					WSF[xidx][yidx][time_info[3]].SPH2 = atof(inputString);
					if (DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[xidx][yidx][time_info[3]].SPH2);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "U10M") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					WSF[xidx][yidx][time_info[3]].U10M = atof(inputString);
					if (DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[xidx][yidx][time_info[3]].U10M);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "V10M") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					WSF[xidx][yidx][time_info[3]].V10M = atof(inputString);
					if (DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[xidx][yidx][time_info[3]].V10M);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "T02M") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					WSF[xidx][yidx][time_info[3]].T02M = atof(inputString);
					if (DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[xidx][yidx][time_info[3]].T02M);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "TCLD") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					WSF[xidx][yidx][time_info[3]].TCLD = atof(inputString);
					if (DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[xidx][yidx][time_info[3]].TCLD);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "PBLH") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					WSF[xidx][yidx][time_info[3]].PBLH = atof(inputString);
					if (DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[xidx][yidx][time_info[3]].PBLH);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "LHTF") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					WSF[xidx][yidx][time_info[3]].LHTF = atof(inputString);
					if (DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[xidx][yidx][time_info[3]].LHTF);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "USTR") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					WSF[xidx][yidx][time_info[3]].USTR = atof(inputString);
					if (DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[xidx][yidx][time_info[3]].USTR);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "RGHS") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					WSF[xidx][yidx][time_info[3]].RGHS = atof(inputString);
					if (DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[xidx][yidx][time_info[3]].RGHS);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "PTRO") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					WSF[xidx][yidx][time_info[3]].PTRO = atof(inputString);
					if (DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[xidx][yidx][time_info[3]].PTRO);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "SHGT") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					WSF[xidx][yidx][time_info[3]].SHGT = atof(inputString);
					if (DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[xidx][yidx][time_info[3]].SHGT);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}
		}
		loopcount = 0;
		
		/////////////////////////////
		// READ 3-DIMENSIONAL DATA //
		/////////////////////////////

		while (sigmacount < num_w) {
			//system("Pause");
			while (loopcount < NUM_OF_DATA_TYPE_WAB) {
				//system("Pause");
				read_prop_mdata(fd, time_info, &sigma_idx, data_type);
				time_info[3] /= 3;
	
				if (strcmp(data_type, "TEMP") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						WAB[xidx][yidx][sigma_idx][time_info[3]].TEMP = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[xidx][yidx][sigma_idx][time_info[3]].TEMP);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
				}
				else if (strcmp(data_type, "UWND") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						WAB[xidx][yidx][sigma_idx][time_info[3]].UWND = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[xidx][yidx][sigma_idx][time_info[3]].UWND);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
				}
				else if (strcmp(data_type, "VWND") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						WAB[xidx][yidx][sigma_idx][time_info[3]].VWND = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[xidx][yidx][sigma_idx][time_info[3]].VWND);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
				}
				else if (strcmp(data_type, "WWND") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						//printf("1111\n");
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						WAB[xidx][yidx][sigma_idx][time_info[3]].WWND = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[xidx][yidx][sigma_idx][time_info[3]].WWND);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
				}
				else if (strcmp(data_type, "RELH") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						WAB[xidx][yidx][sigma_idx][time_info[3]].RELH = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[xidx][yidx][sigma_idx][time_info[3]].RELH);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
				}
				else if (strcmp(data_type, "PRES") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						WAB[xidx][yidx][sigma_idx][time_info[3]].PRES = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[xidx][yidx][sigma_idx][time_info[3]].PRES);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
					//printf("time = %d, sigma = %d\n", time_info[3], sigma_idx);
				}
			}
			loopcount = 0;
			sigmacount++;
		}
		sigmacount = 0;
		timecount++;
		//printf("time = %d, sigma = %d\n", time_info[3], sigma_idx);
		
	}


	// // Delete Time Dimension Memory of WAB
	// for (int nx = 0; nx < num_u; nx++){
	// 	for (int ny = 0; ny < num_v; ny++){
	// 		for (int nz = 0; nz < num_w; nz++){
	// 			free(WAB[nx][ny][nz]);
	// 			//delete[] WAB[nx][ny][nz];
	// 		}
	// 	}
	// }
	// // Delete Z-Dimension Memory of WAB
	// for (int nx = 0; nx < num_u; nx++){
	// 	for (int ny = 0; ny < num_v; ny++){
	// 		free(WAB[nx][ny]);
	// 		//delete[] WAB[nx][ny];
	// 	}
	// }
	// // Delete Y-Dimension Memory of WAB
	// for (int nx = 0; nx < num_u; nx++){
	// 	free(WAB[nx]);
	// 	//delete[] WAB[nx];
	// }
	// // Delete X-Dimesion Memory of WAB
	// free(WAB);
	// //delete[] WAB;

	// // Delete Time Dimension Memory of WSF
	// for (int nx = 0; nx < num_u; nx++) {
	// 	for (int ny = 0; ny < num_v; ny++) {
	// 		free(WSF[nx][ny]);
	// 	}
	// }
	// // Delete Y-Dimension Memory of WSF
	// for (int nx = 0; nx < num_u; nx++) {
	// 	free(WSF[nx]);
	// }
	// // Delete X-Dimesion Memory of WSF
	// free(WSF);
 
	fclose(fd);

	//system("leaks a.out > leaks_result_temp; cat leaks_result_temp | grep leaked && rm - rf leaks_result_temp");
} */


void coordinate_transform_sigma_to_z(windab_gfs* WAB, windsf_gfs* WSF, float* sig2z, int num_u, int num_v, int num_w, int num_t)
{

	float Es0, Es1;
	float Q0, Q1;
	float Tv0, Tv1, Tv01;
	float delz;

	int idx3 = 0;
	int idx4 = 0;

	for(int nx=0; nx<num_u; nx++){
		for(int ny=0; ny<num_v; ny++){

			for(int nt=0; nt<num_t; nt++){

				idx4 = nx*num_v*num_w*num_t + ny*num_w*num_t + nt;
				idx3 = nx*num_v*num_t + ny*num_t + nt;

				sig2z[idx4] = WSF[idx3].SHGT;

				Q0 = WSF[idx3].SPH2;
				Es1 = exp(21.4-(5351/WAB[idx4].TEMP));
				Q1 = 0.622*Es1*WAB[idx4].RELH/WAB[idx4].PRES;
				Tv0 = WSF[idx3].T02M*(1+0.61*Q0);
				Tv1 = WAB[idx4].TEMP*(1+0.61*Q1);

				Tv01 = (Tv0+Tv1)/2;

				delz = log(WSF[idx3].PRSS/WAB[idx4].PRES)*287.04*Tv01/9.81;

				//sig2z[nx][ny][1][nt] = delz;
				sig2z[idx4+num_t] = sig2z[idx4] + delz;

			}

			for(int nz=1; nz<num_w-1; nz++){
				for(int nt=0; nt<num_t; nt++){

					idx4 = nx*num_v*num_w*num_t + ny*num_w*num_t + nz*num_t + nt;

					Es0 = exp(21.4-(5351/WAB[idx4-num_t].TEMP));
					Es1 = exp(21.4-(5351/WAB[idx4].TEMP));

					Q0 = 0.622*Es0*WAB[idx4-num_t].RELH/WAB[idx4-num_t].PRES;
					Q1 = 0.622*Es1*WAB[idx4].RELH/WAB[idx4].PRES;

					Tv0 = WAB[idx4-num_t].TEMP*(1+0.61*Q0);
					Tv1 = WAB[idx4].TEMP*(1+0.61*Q1);
					Tv01 = (Tv0+Tv1)/2;

					delz = log(WAB[idx4-num_t].PRES/WAB[idx4].PRES)*287.04*Tv01/9.81;

					//sig2z[nx][ny][nz+1][nt] = delz;
					sig2z[idx4+num_t] = sig2z[idx4] + delz;

				}
			}
		}
	}

	if(DEBUG_SIG2Z) {
		for(int nx=0; nx<num_u; nx++){
			for(int ny=0; ny<num_v; ny++){
				for(int nt=0; nt<num_t; nt++){
					for(int nz=0; nz<num_w; nz++){
						idx4 = nx*num_v*num_w*num_t + ny*num_w*num_t + nz*num_t + nt;
						printf("sig2z[%d][%d][%d][%d] = %f \n",nx, ny, nz, nt, sig2z[idx4]);
					}
					printf("\n");
				}
			}
			printf("\n");
			printf("\n");
		}
		scanf("%d", &idx3);
	}

	for(int nnn=0; nnn<10; nnn++){

		//printf("%d  ",30*nnn*nnn-25*nnn+5);
	}


}

void calculate_Richardson_number_GFS(windab_gfs* WAB, windsf_gfs* WSF, float* sig2z, int num_u, int num_v, int num_w, int num_t)
{

	float PT0, PT1; // Potential temperature
	float P0, P1; // Pressure (hpa)
	float Ri; // Richardson number

	int idx = 0;
	int idx0 = 0;

	for(int nx=0; nx<num_u; nx++){
		for(int ny=0; ny<num_v; ny++){
			for(int nt=0; nt<num_t; nt++){

				int nz = 0;

				idx = nx*num_v*num_w*num_t + ny*num_w*num_t + nz*num_t + nt;

				P0 = WAB[idx].PRES;
				P1 = WAB[idx+num_t].PRES;

				PT0 = WAB[idx].TEMP*pow((1000/P0),0.286);
				PT1 = WAB[idx+num_t].TEMP*pow((1000/P1),0.286);

				Ri = 9.81*(PT1-PT0)*(sig2z[idx+num_t]-sig2z[idx])/((PT1+PT0)/2*((WAB[idx].UWND-WAB[idx+num_t].UWND)*(WAB[idx].UWND-WAB[idx+num_t].UWND)+(WAB[idx].VWND-WAB[idx+num_t].VWND)*(WAB[idx].VWND-WAB[idx+num_t].VWND)));

				WAB[idx].RICHARDSON_NUMBER = Ri;

				if (DEBUG_RI) {
					printf("RICHARDSON_NUMBER[%d][%d][%d][%d] = %f \n",nx, ny, nz, nt, WAB[idx].RICHARDSON_NUMBER);
					printf("delu square = %f \n",nx, ny, nz, nt, ((WAB[idx].UWND-WAB[idx+num_t].UWND)*(WAB[idx].UWND-WAB[idx+num_t].UWND)+(WAB[idx].VWND-WAB[idx+num_t].VWND)*(WAB[idx].VWND-WAB[idx+num_t].VWND)));
				}

			}

			for(int nz=1; nz<num_w-1; nz++){
				for(int nt=0; nt<num_t; nt++){

					idx = nx*num_v*num_w*num_t + ny*num_w*num_t + nz*num_t + nt;
					idx0 = nx*num_v*num_w*num_t + ny*num_w*num_t + nt;

					Ri = WAB[idx0].RICHARDSON_NUMBER * (sig2z[idx0]/sig2z[idx]) * (sig2z[idx0]/sig2z[idx]);

					WAB[idx].RICHARDSON_NUMBER = Ri;

					if (DEBUG_RI) {
						printf("RICHARDSON_NUMBER[%d][%d][%d][%d] = %f \n",nx, ny, nz, nt, WAB[idx].RICHARDSON_NUMBER);
						printf("delu square = %f \n",nx, ny, nz, nt, ((WAB[idx].UWND-WAB[idx+num_t].UWND)*(WAB[idx].UWND-WAB[idx+num_t].UWND)+(WAB[idx].VWND-WAB[idx+num_t].VWND)*(WAB[idx].VWND-WAB[idx+num_t].VWND)));
					}

				}
			}
		}
	}
	if (DEBUG_RI) scanf("%d", &idx);
}

void calculate_Richardson_number_GDAS(windab_gdas* WAB, windsf_gdas* WSF, int num_u, int num_v, int num_w, int num_t)
{

	float PT0, PT1; // Potential temperature
	float P0, P1; // Pressure (hpa)
	float Ri; // Richardson number

	int idx = 0;
	int idx0 = 0;
	int idx3 = 0;

	float pres_table[23] = {1000, 975, 950, 925, 900, 
						850, 800, 750, 700, 650,
						600, 550, 500, 450, 400,
						350, 300, 250, 200, 150,
						100, 50, 20};

	for(int nx=0; nx<num_u; nx++){
		for(int ny=0; ny<num_v; ny++){
			for(int nt=0; nt<num_t; nt++){

				idx3 = nx*num_v*num_t + ny*num_t + nt;

				float avg_u5 = 0;
				float avg_v5 = 0;
				float avg_T5 = 0;
				float avg_H5 = 0;

				float avg_u15 = 0;
				float avg_v15 = 0;
				float avg_T15 = 0;
				float avg_H15 = 0;

				for(int nz=0; nz<num_w; nz++) {
					idx = nx*num_v*num_w*num_t + ny*num_w*num_t + nz*num_t + nt;
					if(nz<5){
						avg_u5 += WAB[idx].UWND;
						avg_v5 += WAB[idx].VWND;
						avg_T5 += WAB[idx].TEMP*pow((1000/pres_table[nz]),0.286);
						avg_H5 += WAB[idx].HGTS;
					}
					avg_u15 += WAB[idx].UWND;
					avg_v15 += WAB[idx].VWND;
					avg_T15 += WAB[idx].TEMP*pow((1000/pres_table[nz]),0.286);
					avg_H15 += WAB[idx].HGTS;
				}

				avg_u5 /= 5.0;
				avg_v5 /= 5.0;
				avg_T5 /= 5.0;
				avg_H5 /= 5.0;

				avg_u15 /= 15.0;
				avg_v15 /= 15.0;
				avg_T15 /= 15.0;
				avg_H15 /= 15.0;



				int nz = 0;

				idx = nx*num_v*num_w*num_t + ny*num_w*num_t + nz*num_t + nt;

				// P0 = pres_table[4]; //WAB[idx].PRES;
				// P1 = pres_table[14]; //WAB[idx+num_t].PRES;

				// PT0 = WAB[idx].TEMP*pow((1000/P0),0.286);
				// PT1 = WAB[idx+num_t].TEMP*pow((1000/P1),0.286);

				//Ri = 9.81*(PT1-PT0)*(WAB[idx+num_t].HGTS-WAB[idx].HGTS)/((PT1+PT0)/2*((WAB[idx].UWND-WAB[idx+num_t].UWND)*(WAB[idx].UWND-WAB[idx+num_t].UWND)+(WAB[idx].VWND-WAB[idx+num_t].VWND)*(WAB[idx].VWND-WAB[idx+num_t].VWND)));
				Ri = 9.81*(avg_T15-avg_T5)*(avg_H15-avg_H5)/((avg_T15+avg_T5)/2*((avg_u5-avg_u15)*(avg_u5-avg_u15)+(avg_v5-avg_v15)*(avg_v5-avg_v15)));
				
				WSF[idx3].RICHARDSON_NUMBER = Ri;

				if (DEBUG_RI) {

					printf("avg_u5 = %f \n", avg_u5);
					printf("avg_v5 = %f \n", avg_v5);
					printf("avg_T5 = %f \n", avg_T5);
					printf("avg_H5 = %f \n", avg_H5);
					printf("avg_u15 = %f \n", avg_u15);
					printf("avg_v15 = %f \n", avg_v15);
					printf("avg_T15 = %f \n", avg_T15);
					printf("avg_H15 = %f \n\n", avg_H15);

					printf("RICHARDSON_NUMBER[%d][%d][%d] = %f \n",nx, ny, nt, WSF[idx3].RICHARDSON_NUMBER);
					//printf("WAB[%d][%d][%d][%d].UWND = %f \n", nx, ny, nz, nt, WAB[idx].UWND);
					//printf("WAB[%d][%d][%d][%d].UWND = %f \n", nx, ny, nz+1, nt, WAB[idx+num_t].UWND);
					//printf("WAB[%d][%d][%d][%d].VWND = %f \n", nx, ny, nz, nt, WAB[idx].VWND);
					//printf("WAB[%d][%d][%d][%d].VWND = %f \n", nx, ny, nz+1, nt, WAB[idx+num_t].VWND);
					//printf("delu square = %f \n",nx, ny, nz, nt, ((WAB[idx].UWND-WAB[idx+num_t].UWND)*(WAB[idx].UWND-WAB[idx+num_t].UWND)+(WAB[idx].VWND-WAB[idx+num_t].VWND)*(WAB[idx].VWND-WAB[idx+num_t].VWND)));
				}

			}

			// for(int nz=1; nz<num_w-1; nz++){
			// 	for(int nt=0; nt<num_t; nt++){

			// 		idx = nx*num_v*num_w*num_t + ny*num_w*num_t + nz*num_t + nt;
			// 		idx0 = nx*num_v*num_w*num_t + ny*num_w*num_t + nt;

			// 		Ri = WAB[idx0].RICHARDSON_NUMBER * (WSF[idx].SHTF/WAB[idx].HGTS) * (WSF[idx].SHTF/WAB[idx].HGTS);

			// 		WAB[idx].RICHARDSON_NUMBER = Ri;

			// 		if (DEBUG_RI) {
			// 			printf("RICHARDSON_NUMBER[%d][%d][%d][%d] = %f \n",nx, ny, nz, nt, WAB[idx].RICHARDSON_NUMBER);
			// 			printf("WAB[%d][%d][%d][%d].UWND = %f \n", nx, ny, nz, nt, WAB[idx].UWND);
			// 			printf("WAB[%d][%d][%d][%d].UWND = %f \n", nx, ny, nz+1, nt, WAB[idx+num_t].UWND);
			// 			printf("WAB[%d][%d][%d][%d].VWND = %f \n", nx, ny, nz, nt, WAB[idx].VWND);
			// 			printf("WAB[%d][%d][%d][%d].VWND = %f \n", nx, ny, nz+1, nt, WAB[idx+num_t].VWND);
			// 			printf("delu square = %f \n",nx, ny, nz, nt, ((WAB[idx].UWND-WAB[idx+num_t].UWND)*(WAB[idx].UWND-WAB[idx+num_t].UWND)+(WAB[idx].VWND-WAB[idx+num_t].VWND)*(WAB[idx].VWND-WAB[idx+num_t].VWND)));
			// 		}

			// 	}
			// }
		}
	}
	if (DEBUG_RI) scanf("%d", &idx);
}

void calculate_Stability_parameter_GFS(windab_gfs* WAB, windsf_gfs* WSF, float* sig2z, int num_u, int num_v, int num_w, int num_t)
{

	float s, t, v; // 
	float Zo, Zh; // Roughness length for momentum, heat
	float Sp; // Stability Parameter
	float Pm, Ph; // the normalized profiles (φ) for heat (h) and momentum (m)
	float k = 0.4; // Von Kármán's constant
	float beta = 5.0;
	float Ri; // Richardson_number
	float stz, stz0, delu; // sig2z, sig2z[0], delta u
	float Kh, Khor; // vertial and horizontal mixing coefficient
	float z_zi; // z/Zi

	int idx = 0;
	int idx3 = 0;
	int idx0 = 0;


	for(int nx=0; nx<num_u; nx++){
		for(int ny=0; ny<num_v; ny++){
			for(int nz=0; nz<num_w-1; nz++){
				for(int nt=0; nt<num_t; nt++){

					idx = nx*num_v*num_w*num_t + ny*num_w*num_t + nz*num_t + nt;
					idx3 = nx*num_v*num_t + ny*num_t + nt;
					idx0 = nx*num_v*num_w*num_t + ny*num_w*num_t + nt;

					if (sig2z[idx]>=0){
						stz = sig2z[idx];
					}
					else{
						stz = sig2z[idx+num_t]/10;
					}

					if (sig2z[idx0]>=0){
						stz0 = sig2z[idx0];
					}
					else{
						stz0 = sig2z[idx0+num_t]/10;
					}

					Zo = WSF[idx3].RGHS;
					Zh = Zo/10;

					s = log(stz/Zo + 1.0);
					t = log(stz/Zh + 1.0);
					v = log(10.0);

					if(nz==0){
						z_zi = stz0/WSF[idx3].PBLH;
					}
					else {
						z_zi = stz/WSF[idx3].PBLH;
					}

					delu = sqrt((WAB[idx+num_t].UWND-WAB[idx].UWND)*(WAB[idx+num_t].UWND-WAB[idx].UWND)+(WAB[idx+num_t].VWND-WAB[idx].VWND)*(WAB[idx+num_t].VWND-WAB[idx].VWND));

					Ri = WAB[idx].RICHARDSON_NUMBER;

					if(Ri<=0){
						Sp = Ri * (s*s/t - 0.50);
					}
					else if(Ri<=0.08){
						Sp = (-t+2*s*beta*Ri+sqrt(t*t-4*s*t*beta*Ri+4*s*s*beta*Ri))/(2*beta*(1-beta*Ri));
					}
					else{
						Sp = (0.005*s+41.2)*Ri*Ri + (1.18*s-1.5*v-1.37)*Ri;
					}

					Pm = 1 + Sp*(1+2/3*exp(-0.35*Sp)*(1-0.35*Sp+5));
					Ph = 0.923*(1+Sp*(sqrt(1+2/3*Sp)+2/3*exp(-0.35*Sp)*(1-0.35*Sp+5)));

					WAB[idx].STABILITY_PARAMETER = Sp;
					WAB[idx].PHIM = Pm;
					WAB[idx].PHIH = Ph;
					WAB[idx].FRICTION_VELOCITY = k*stz0*delu/(Pm*(stz));

					if(nz==0) {
						Kh = k*WAB[idx].FRICTION_VELOCITY/Ph*stz0*(1-z_zi)*(1-z_zi);
					}
					else if(z_zi<=0.1) {
						Kh = k*WAB[idx].FRICTION_VELOCITY/Ph*stz*(1-z_zi)*(1-z_zi);
					}
					else {
						Kh = k*WAB[idx].FRICTION_VELOCITY/(Ph/Pm)*stz*(1-z_zi)*(1-z_zi);
					}

					if(nx==0){
						if(ny==0){
							Khor = (0.14*GRIDSIZE)*(0.14*GRIDSIZE)/sqrt(2)*sqrt(
								(((WAB[idx+2*num_v*num_w*num_t+num_w*num_t].VWND-WAB[idx+num_v*num_w*num_t+num_w*num_t].VWND)/GRIDSIZE)+
								((WAB[idx+num_v*num_w*num_t+2*num_w*num_t].UWND-WAB[idx+num_v*num_w*num_t+num_w*num_t].UWND)/GRIDSIZE))*
								(((WAB[idx+2*num_v*num_w*num_t+num_w*num_t].VWND-WAB[idx+num_v*num_w*num_t+num_w*num_t].VWND)/GRIDSIZE)+
								((WAB[idx+num_v*num_w*num_t+2*num_w*num_t].UWND-WAB[idx+num_v*num_w*num_t+num_w*num_t].UWND)/GRIDSIZE))+
								0+
								(((WAB[idx+2*num_v*num_w*num_t+num_w*num_t].UWND-WAB[idx+num_v*num_w*num_t+num_w*num_t].UWND)/GRIDSIZE)-
								((WAB[idx+num_v*num_w*num_t+2*num_w*num_t].VWND-WAB[idx+num_v*num_w*num_t+num_w*num_t].VWND)/GRIDSIZE))*
								(((WAB[idx+2*num_v*num_w*num_t+num_w*num_t].UWND-WAB[idx+num_v*num_w*num_t+num_w*num_t].UWND)/GRIDSIZE)-
								((WAB[idx+num_v*num_w*num_t+2*num_w*num_t].VWND-WAB[idx+num_v*num_w*num_t+num_w*num_t].VWND)/GRIDSIZE))
								);
						}
						else{
							Khor = (0.14*GRIDSIZE)*(0.14*GRIDSIZE)/sqrt(2)*sqrt(
								(((WAB[idx+2*num_v*num_w*num_t].VWND-WAB[idx+num_v*num_w*num_t].VWND)/GRIDSIZE)+
								((WAB[idx+num_v*num_w*num_t+num_w*num_t].UWND-WAB[idx+num_v*num_w*num_t].UWND)/GRIDSIZE))*
								(((WAB[idx+2*num_v*num_w*num_t].VWND-WAB[idx+num_v*num_w*num_t].VWND)/GRIDSIZE)+
								((WAB[idx+num_v*num_w*num_t+num_w*num_t].UWND-WAB[idx+num_v*num_w*num_t].UWND)/GRIDSIZE))+
								0+
								(((WAB[idx+2*num_v*num_w*num_t].UWND-WAB[idx+num_v*num_w*num_t].UWND)/GRIDSIZE)-
								((WAB[idx+num_v*num_w*num_t+num_w*num_t].VWND-WAB[idx+num_v*num_w*num_t].VWND)/GRIDSIZE))*
								(((WAB[idx+2*num_v*num_w*num_t].UWND-WAB[idx+num_v*num_w*num_t].UWND)/GRIDSIZE)-
								((WAB[idx+num_v*num_w*num_t+num_w*num_t].VWND-WAB[idx+num_v*num_w*num_t].VWND)/GRIDSIZE))
								);
						}
					}
					else{
						if(ny==0){
							Khor = (0.14*GRIDSIZE)*(0.14*GRIDSIZE)/sqrt(2)*sqrt(
								(((WAB[idx+num_v*num_w*num_t+num_w*num_t].VWND-WAB[idx+num_w*num_t].VWND)/GRIDSIZE)+
								((WAB[idx+2*num_w*num_t].UWND-WAB[idx+num_w*num_t].UWND)/GRIDSIZE))*
								(((WAB[idx+num_v*num_w*num_t+num_w*num_t].VWND-WAB[idx+num_w*num_t].VWND)/GRIDSIZE)+
								((WAB[idx+2*num_w*num_t].UWND-WAB[idx+num_w*num_t].UWND)/GRIDSIZE))+
								0+
								(((WAB[idx+num_v*num_w*num_t+num_w*num_t].UWND-WAB[idx+num_w*num_t].UWND)/GRIDSIZE)-
								((WAB[idx+2*num_w*num_t].VWND-WAB[idx+num_w*num_t].VWND)/GRIDSIZE))*
								(((WAB[idx+num_v*num_w*num_t+num_w*num_t].UWND-WAB[idx+num_w*num_t].UWND)/GRIDSIZE)-
								((WAB[idx+2*num_w*num_t].VWND-WAB[idx+num_w*num_t].VWND)/GRIDSIZE))
								);
						}
						else{
							Khor = (0.14*GRIDSIZE)*(0.14*GRIDSIZE)/sqrt(2)*sqrt(
								(((WAB[idx+num_v*num_w*num_t].VWND-WAB[idx].VWND)/GRIDSIZE)+
								((WAB[idx+num_w*num_t].UWND-WAB[idx].UWND)/GRIDSIZE))*
								(((WAB[idx+num_v*num_w*num_t].VWND-WAB[idx].VWND)/GRIDSIZE)+
								((WAB[idx+num_w*num_t].UWND-WAB[idx].UWND)/GRIDSIZE))+
								0+
								(((WAB[idx+num_v*num_w*num_t].UWND-WAB[idx].UWND)/GRIDSIZE)-
								((WAB[idx+num_w*num_t].VWND-WAB[idx].VWND)/GRIDSIZE))*
								(((WAB[idx+num_v*num_w*num_t].UWND-WAB[idx].UWND)/GRIDSIZE)-
								((WAB[idx+num_w*num_t].VWND-WAB[idx].VWND)/GRIDSIZE))
								);
						}
					}
					
					WAB[idx].KVER = Kh;
					WAB[idx].KHOR = Khor;

					if (DEBUG_Sp) {
						printf("STABILITY_PARAMETER[%d][%d][%d][%d] = %f \n",nx, ny, nz, nt, WAB[idx].STABILITY_PARAMETER);
						printf("Pm[%d][%d][%d][%d] = %f \n",nx, ny, nz, nt, WAB[idx].PHIM);
						printf("Ph[%d][%d][%d][%d] = %f \n",nx, ny, nz, nt, WAB[idx].PHIH);
						printf("u*[%d][%d][%d][%d] = %f \n",nx, ny, nz, nt, WAB[idx].FRICTION_VELOCITY);
					}
					if (DEBUG_K) {
						//printf("K_VERTICAL[%d][%d][%d][%d] = %f \n",nx, ny, nz, nt, WAB[idx].KVER);
						printf("K_HORIZONTAL[%d][%d][%d][%d] = %f \n",nx, ny, nz, nt, WAB[idx].KHOR);
					}
				}
			}
		}
	}
	if (DEBUG_Sp||DEBUG_K) scanf("%d", &idx);
}

void calculate_Stability_parameter_GDAS(windab_gdas* WAB, windsf_gdas* WSF, int num_u, int num_v, int num_w, int num_t)
{

	float s, t, v; // 
	float Zo, Zh; // Roughness length for momentum, heat
	float Sp; // Stability Parameter
	float Pm, Ph; // the normalized profiles (φ) for heat (h) and momentum (m)
	float k = 0.4; // Von Kármán's constant
	float beta = 5.0;
	float Ri; // Richardson_number
	float stz, stz0, delu; // sig2z, sig2z[0], delta u
	float Kh, Khor; // vertial and horizontal mixing coefficient
	float z_zi; // z/Zi

	float pres_table[23] = {1000, 975, 950, 925, 900, 
		850, 800, 750, 700, 650,
		600, 550, 500, 450, 400,
		350, 300, 250, 200, 150,
		100, 50, 20};

	int idx = 0;
	int idx3 = 0;
	int idx0 = 0;

	for(int nx=0; nx<num_u-1; nx++){
		for(int ny=0; ny<num_v-1; ny++){

			for(int nz=0; nz<num_w-1; nz++){
				for(int nt=0; nt<num_t; nt++){

					// float avg_u5 = 0;
					// float avg_v5 = 0;
					// //float avg_T5 = 0;
					// float avg_H5 = 0;
		
					// float avg_u15 = 0;
					// float avg_v15 = 0;
					// //float avg_T15 = 0;
					// float avg_H15 = 0;
		
					// for(int nzz=0; nzz<num_w; nzz++) {
					// 	idx = nx*num_v*num_w*num_t + ny*num_w*num_t + nzz*num_t + nt;
					// 	if(nzz<5){
					// 		avg_u5 += WAB[idx].UWND;
					// 		avg_v5 += WAB[idx].VWND;
					// 		//avg_T5 += WAB[idx].TEMP*pow((1000/pres_table[nz]),0.286);
					// 		avg_H5 += WAB[idx].HGTS;
					// 	}
					// 	avg_u15 += WAB[idx].UWND;
					// 	avg_v15 += WAB[idx].VWND;
					// 	//avg_T15 += WAB[idx].TEMP*pow((1000/pres_table[nz]),0.286);
					// 	avg_H15 += WAB[idx].HGTS;
					// }
		
					// avg_u5 /= 5.0;
					// avg_v5 /= 5.0;
					// //avg_T5 /= 5.0;
					// avg_H5 /= 5.0;
		
					// avg_u15 /= 15.0;
					// avg_v15 /= 15.0;
					// //avg_T15 /= 15.0;
					// avg_H15 /= 15.0;

					idx = nx*num_v*num_w*num_t + ny*num_w*num_t + nz*num_t + nt;
					idx3 = nx*num_v*num_t + ny*num_t + nt;
					idx0 = nx*num_v*num_w*num_t + ny*num_w*num_t + nt;

					// if (sig2z[idx]>=0){
					// 	stz = sig2z[idx];
					// }
					// else{
					// 	stz = sig2z[idx+num_t]/10;
					// }

					// if (sig2z[idx0]>=0){
					// 	stz0 = sig2z[idx0];
					// }
					// else{
					// 	stz0 = sig2z[idx0+num_t]/10;
					// }

					/*

					Zo = WAB[idx0].HGTS;
					Zh = Zo/10;

					s = log(WAB[idx].HGTS/Zo + 1.0);
					t = log(WAB[idx].HGTS/Zh + 1.0);
					v = log(10.0);

					// if(nz==0){
					// 	z_zi = stz0/WSF[idx3].PBLH;
					// }
					// else {
					// 	z_zi = stz/WSF[idx3].PBLH;
					// }

					z_zi = WAB[idx].HGTS/WSF[idx3].PBLH;

					//delu = sqrt((avg_u15-avg_u5)*(avg_u15-avg_u5)+(avg_v15-avg_v5)*(avg_v15-avg_v5));
					//delu = sqrt((WAB[idx+num_t].UWND-WAB[idx].UWND)*(WAB[idx+num_t].UWND-WAB[idx].UWND)+(WAB[idx+num_t].VWND-WAB[idx].VWND)*(WAB[idx+num_t].VWND-WAB[idx].VWND));

					Ri = WSF[idx3].RICHARDSON_NUMBER;

					if(Ri<=0){
						Sp = Ri * (s*s/t - 0.50);
					}
					else if(Ri<=0.08){
						Sp = (-t+2*s*beta*Ri+sqrt(t*t-4*s*t*beta*Ri+4*s*s*beta*Ri))/(2*beta*(1-beta*Ri));
					}
					else{
						Sp = (0.005*s+41.2)*Ri*Ri + (1.18*s-1.5*v-1.37)*Ri;
					}

					Pm = 1 + Sp*(1+2/3*exp(-0.35*Sp)*(1-0.35*Sp+5));
					Ph = 0.923*(1+Sp*(sqrt(1+2/3*Sp)+2/3*exp(-0.35*Sp)*(1-0.35*Sp+5)));

					WAB[idx].STABILITY_PARAMETER = Sp;
					WAB[idx].PHIM = Pm;
					WAB[idx].PHIH = Ph;


					if(nz==0) {
						Kh = k*WSF[idx3].FRICTION_VELOCITY/Ph*WAB[idx].HGTS*(1-z_zi)*(1-z_zi);
					}
					else if(z_zi<=0.1) {
						Kh = k*WSF[idx3].FRICTION_VELOCITY/Ph*WAB[idx].HGTS*(1-z_zi)*(1-z_zi);
					}
					else {
						Kh = k*WSF[idx3].FRICTION_VELOCITY/(Ph/Pm)*WAB[idx].HGTS*(1-z_zi)*(1-z_zi);
					} */

					if(nx==0){
						if(ny==0){
							Khor = (0.14*GRIDSIZE)*(0.14*GRIDSIZE)/sqrt(2)*sqrt(
								(((WAB[idx+2*num_v*num_w*num_t+num_w*num_t].VWND-WAB[idx+num_v*num_w*num_t+num_w*num_t].VWND)/GRIDSIZE)+
								((WAB[idx+num_v*num_w*num_t+2*num_w*num_t].UWND-WAB[idx+num_v*num_w*num_t+num_w*num_t].UWND)/GRIDSIZE))*
								(((WAB[idx+2*num_v*num_w*num_t+num_w*num_t].VWND-WAB[idx+num_v*num_w*num_t+num_w*num_t].VWND)/GRIDSIZE)+
								((WAB[idx+num_v*num_w*num_t+2*num_w*num_t].UWND-WAB[idx+num_v*num_w*num_t+num_w*num_t].UWND)/GRIDSIZE))+
								0+
								(((WAB[idx+2*num_v*num_w*num_t+num_w*num_t].UWND-WAB[idx+num_v*num_w*num_t+num_w*num_t].UWND)/GRIDSIZE)-
								((WAB[idx+num_v*num_w*num_t+2*num_w*num_t].VWND-WAB[idx+num_v*num_w*num_t+num_w*num_t].VWND)/GRIDSIZE))*
								(((WAB[idx+2*num_v*num_w*num_t+num_w*num_t].UWND-WAB[idx+num_v*num_w*num_t+num_w*num_t].UWND)/GRIDSIZE)-
								((WAB[idx+num_v*num_w*num_t+2*num_w*num_t].VWND-WAB[idx+num_v*num_w*num_t+num_w*num_t].VWND)/GRIDSIZE))
								);
						}
						else{
							Khor = (0.14*GRIDSIZE)*(0.14*GRIDSIZE)/sqrt(2)*sqrt(
								(((WAB[idx+2*num_v*num_w*num_t].VWND-WAB[idx+num_v*num_w*num_t].VWND)/GRIDSIZE)+
								((WAB[idx+num_v*num_w*num_t+num_w*num_t].UWND-WAB[idx+num_v*num_w*num_t].UWND)/GRIDSIZE))*
								(((WAB[idx+2*num_v*num_w*num_t].VWND-WAB[idx+num_v*num_w*num_t].VWND)/GRIDSIZE)+
								((WAB[idx+num_v*num_w*num_t+num_w*num_t].UWND-WAB[idx+num_v*num_w*num_t].UWND)/GRIDSIZE))+
								0+
								(((WAB[idx+2*num_v*num_w*num_t].UWND-WAB[idx+num_v*num_w*num_t].UWND)/GRIDSIZE)-
								((WAB[idx+num_v*num_w*num_t+num_w*num_t].VWND-WAB[idx+num_v*num_w*num_t].VWND)/GRIDSIZE))*
								(((WAB[idx+2*num_v*num_w*num_t].UWND-WAB[idx+num_v*num_w*num_t].UWND)/GRIDSIZE)-
								((WAB[idx+num_v*num_w*num_t+num_w*num_t].VWND-WAB[idx+num_v*num_w*num_t].VWND)/GRIDSIZE))
								);
						}
					}
					else{
						if(ny==0){
							Khor = (0.14*GRIDSIZE)*(0.14*GRIDSIZE)/sqrt(2)*sqrt(
								(((WAB[idx+num_v*num_w*num_t+num_w*num_t].VWND-WAB[idx+num_w*num_t].VWND)/GRIDSIZE)+
								((WAB[idx+2*num_w*num_t].UWND-WAB[idx+num_w*num_t].UWND)/GRIDSIZE))*
								(((WAB[idx+num_v*num_w*num_t+num_w*num_t].VWND-WAB[idx+num_w*num_t].VWND)/GRIDSIZE)+
								((WAB[idx+2*num_w*num_t].UWND-WAB[idx+num_w*num_t].UWND)/GRIDSIZE))+
								0+
								(((WAB[idx+num_v*num_w*num_t+num_w*num_t].UWND-WAB[idx+num_w*num_t].UWND)/GRIDSIZE)-
								((WAB[idx+2*num_w*num_t].VWND-WAB[idx+num_w*num_t].VWND)/GRIDSIZE))*
								(((WAB[idx+num_v*num_w*num_t+num_w*num_t].UWND-WAB[idx+num_w*num_t].UWND)/GRIDSIZE)-
								((WAB[idx+2*num_w*num_t].VWND-WAB[idx+num_w*num_t].VWND)/GRIDSIZE))
								);
						}
						else{
							Khor = (0.14*GRIDSIZE)*(0.14*GRIDSIZE)/sqrt(2)*sqrt(
								(((WAB[idx+num_v*num_w*num_t].VWND-WAB[idx].VWND)/GRIDSIZE)+
								((WAB[idx+num_w*num_t].UWND-WAB[idx].UWND)/GRIDSIZE))*
								(((WAB[idx+num_v*num_w*num_t].VWND-WAB[idx].VWND)/GRIDSIZE)+
								((WAB[idx+num_w*num_t].UWND-WAB[idx].UWND)/GRIDSIZE))+
								0+
								(((WAB[idx+num_v*num_w*num_t].UWND-WAB[idx].UWND)/GRIDSIZE)-
								((WAB[idx+num_w*num_t].VWND-WAB[idx].VWND)/GRIDSIZE))*
								(((WAB[idx+num_v*num_w*num_t].UWND-WAB[idx].UWND)/GRIDSIZE)-
								((WAB[idx+num_w*num_t].VWND-WAB[idx].VWND)/GRIDSIZE))
								);
						}
					}
					
					//WAB[idx].KVER = Kh;
					WAB[idx].KHOR = Khor;

					if (DEBUG_Sp) {
						printf("STABILITY_PARAMETER[%d][%d][%d][%d] = %f \n",nx, ny, nz, nt, WAB[idx].STABILITY_PARAMETER);
						printf("Pm[%d][%d][%d][%d] = %f \n",nx, ny, nz, nt, WAB[idx].PHIM);
						printf("Ph[%d][%d][%d][%d] = %f \n",nx, ny, nz, nt, WAB[idx].PHIH);
						printf("u*[%d][%d][%d][%d] = %f \n",nx, ny, nz, nt, WSF[idx3].FRICTION_VELOCITY);
					}
					if (DEBUG_K) {
						//printf("K_VERTICAL[%d][%d][%d][%d] = %f \n",nx, ny, nz, nt, WAB[idx].KVER);
						printf("K_HORIZONTAL[%d][%d][%d][%d] = %f \n",nx, ny, nz, nt, WAB[idx].KHOR);
					}
				}
			}
		}
	}
	if (DEBUG_Sp||DEBUG_K) scanf("%d", &idx);
}



void read_meteorological_data_GFS(windab_gfs* WAB, windsf_gfs* WSF, int num_u, int num_v, int num_w, int num_t)
{
	char* debug;
	//scanf("%s",&debug);

	float X0 = 126.5;
	float Y0 = 37.0;
	float resolution = 0.25;

	float centerX = 127.0;
	float centerY = 37.5;

	// // DIMENSION SETTING
	// int num_u = 5;
	// int num_v = 5;
	// int num_w = 10;
	// int num_t = 4;

	// int num_wind_surface = num_u * num_v * num_t;
	// int num_wind_above = num_u * num_v * num_w * num_t;

	// windab**** WAB = (windab****)malloc(num_u * sizeof(windab***));
	// for (int nx = 0; nx < num_u; nx++) {
	// 	WAB[nx] = (windab***)malloc(num_v * sizeof(windab**));
	// 	for (int ny = 0; ny < num_v; ny++) {
	// 		WAB[nx][ny] = (windab**)malloc(num_w * sizeof(windab*));
	// 		for (int nz = 0; nz < num_w; nz++) {
	// 			WAB[nx][ny][nz] = (windab*)malloc(num_t * sizeof(windab));
	// 			for (int nt = 0; nt < num_t; nt++)
	// 				memset(&WAB[nx][ny][nz][nt], 0, sizeof(windab));
	// 		}
	// 	}
	// }

	// windsf*** WSF = (windsf***)malloc(num_u * sizeof(windsf**));
	// for (int nx = 0; nx < num_u; nx++) {
	// 	WSF[nx] = (windsf**)malloc(num_v * sizeof(windsf*));
	// 	for (int ny = 0; ny < num_v; ny++) {
	// 		WSF[nx][ny] = (windsf*)malloc(num_t * sizeof(windsf));
	// 		for (int nt = 0; nt < num_t; nt++)
	// 			memset(&WSF[nx][ny][nt], 0, sizeof(windsf));
	// 	}
	// }

	// if (DEBUG_MEMSET) {
	// 	for (int nx = 0; nx < num_u; nx++)
	// 		for (int ny = 0; ny < num_v; ny++)
	// 			for (int nz = 0; nz < num_w; nz++)
	// 				for (int nt = 0; nt < num_t; nt++) {
	// 					printf("WAB[%d][%d][%d][%d].TEMP = %f\n", nx, ny, nz, nt, WAB[nx][ny][nz][nt].TEMP);
	// 					printf("WAB[%d][%d][%d][%d].RELH = %f\n", nx, ny, nz, nt, WAB[nx][ny][nz][nt].RELH);
	// 					printf("WAB[%d][%d][%d][%d].PRES = %f\n", nx, ny, nz, nt, WAB[nx][ny][nz][nt].PRES);
	// 					printf("WAB[%d][%d][%d][%d].UWND = %f\n", nx, ny, nz, nt, WAB[nx][ny][nz][nt].UWND);
	// 					printf("WAB[%d][%d][%d][%d].VWND = %f\n", nx, ny, nz, nt, WAB[nx][ny][nz][nt].VWND);
	// 					printf("WAB[%d][%d][%d][%d].WWND = %f\n", nx, ny, nz, nt, WAB[nx][ny][nz][nt].WWND);
	// 				}
	// }

	//printf("/// SIZE = %d\n", sizeof(windab*));
	//printf("/// SIZE = %d\n", sizeof(WAB[0]));
	//printf("/// SIZE = %d\n", sizeof(WAB[0][0]));
	//printf("/// SIZE = %d\n", sizeof(WAB[0][0][0]));
	//printf("/// SIZE = %d\n", sizeof(WAB[0][0][0][0]));

	char ch;
	char FileName[128];
	char inputString[1000];

	sprintf(FileName, "./input/mdata50.txt");

	FILE* fd;
	fd = fopen(FileName, "r");
	int end;

	int time_info[4]; //	YY, MM, DD, TT
	int xidx, yidx, sigma_idx;
	char* data_type = (char*)malloc(4*sizeof(char));

	int loopcount = 0;
	int sigmacount = 0;
	int timecount = 0;

	int idx = 0;

	while (timecount < num_t) {

		//system("Pause");
		read_init_mdata(fd);
		//scanf("%s",debug);
		//read_prop(fd, time_info, &sigma_idx, data_type);

		///////////////////////
		// READ SURFACE DATA //
		///////////////////////

		while (loopcount < NUM_OF_DATA_TYPE_WSF) {
			//system("Pause");
			//printf("%p\n", &sigma_idx);
			read_prop_mdata(fd, time_info, &sigma_idx, data_type);
			time_info[3] /= 3;

			if(DEBUG_LCOUNT) printf("loopcount = %d\n", loopcount);

			if (strcmp(data_type, "PRSS") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].PRSS = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].PRSS);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "MSLE") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].MSLE = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].MSLE);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "UMOF") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].UMOF = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].UMOF);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "VMOF") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].VMOF = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].VMOF);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "TPP6") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].TPP6 = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].TPP6);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "SHTF") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].SHTF = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].SHTF);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "DSWF") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].DSWF = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].DSWF);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "SPH2") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].SPH2 = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].SPH2);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "U10M") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].U10M = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].U10M);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "V10M") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].V10M = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].V10M);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "T02M") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].T02M = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].T02M);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "TCLD") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].TCLD = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].TCLD);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "PBLH") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].PBLH = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].PBLH);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "LHTF") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].LHTF = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].LHTF);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "USTR") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].USTR = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].USTR);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "RGHS") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].RGHS = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].RGHS);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "PTRO") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].PTRO = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].PTRO);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "SHGT") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].SHGT = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].SHGT);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}
			// else {
			// 	for (int i = 0; i < num_u * num_v; i++) {
			// 		end = fscanf(fd, "%s", &inputString);
			// 		end = fscanf(fd, "%s", &inputString);
			// 		end = fscanf(fd, "%s", &inputString);
			// 	}
			// 	ch = fgetc(fd);
			// 	ch = fgetc(fd);
			// 	ch = fgetc(fd);
			// 	ch = fgetc(fd);
			// 	//read_prop(fd, time_info, &sigma_idx, data_type);
			// }
		}
		loopcount = 0;
		
		/////////////////////////////
		// READ 3-DIMENSIONAL DATA //
		/////////////////////////////

		while (sigmacount < num_w) {
			//system("Pause");
			while (loopcount < NUM_OF_DATA_TYPE_WAB) {
				//system("Pause");
				read_prop_mdata(fd, time_info, &sigma_idx, data_type);
				time_info[3] /= 3;

				if(DEBUG_LCOUNT) printf("sigmacount = %d\n", sigmacount);
	
				if (strcmp(data_type, "TEMP") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						idx = xidx*num_v*num_w*num_t + yidx*num_w*num_t + sigma_idx*num_t + time_info[3];
						WAB[idx].TEMP = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[idx].TEMP);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
				}
				else if (strcmp(data_type, "UWND") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						idx = xidx*num_v*num_w*num_t + yidx*num_w*num_t + sigma_idx*num_t + time_info[3];
						WAB[idx].UWND = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[idx].UWND);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
				}
				else if (strcmp(data_type, "VWND") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						idx = xidx*num_v*num_w*num_t + yidx*num_w*num_t + sigma_idx*num_t + time_info[3];
						WAB[idx].VWND = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[idx].VWND);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
				}
				else if (strcmp(data_type, "WWND") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						//printf("1111\n");
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						idx = xidx*num_v*num_w*num_t + yidx*num_w*num_t + sigma_idx*num_t + time_info[3];
						WAB[idx].WWND = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[idx].WWND);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
				}
				else if (strcmp(data_type, "RELH") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						idx = xidx*num_v*num_w*num_t + yidx*num_w*num_t + sigma_idx*num_t + time_info[3];
						WAB[idx].RELH = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[idx].RELH);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
				}
				else if (strcmp(data_type, "PRES") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						idx = xidx*num_v*num_w*num_t + yidx*num_w*num_t + sigma_idx*num_t + time_info[3];
						WAB[idx].PRES = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[idx].PRES);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
					//printf("time = %d, sigma = %d\n", time_info[3], sigma_idx);
				}
				//printf("loopcount = %d\n", loopcount);
			}
			loopcount = 0;
			sigmacount++;
		}
		sigmacount = 0;
		timecount++;
		//printf("time = %d, sigma = %d\n", time_info[3], sigma_idx);
		
	}


	// // Delete Time Dimension Memory of WAB
	// for (int nx = 0; nx < num_u; nx++){
	// 	for (int ny = 0; ny < num_v; ny++){
	// 		for (int nz = 0; nz < num_w; nz++){
	// 			free(WAB[nx][ny][nz]);
	// 			//delete[] WAB[nx][ny][nz];
	// 		}
	// 	}
	// }
	// // Delete Z-Dimension Memory of WAB
	// for (int nx = 0; nx < num_u; nx++){
	// 	for (int ny = 0; ny < num_v; ny++){
	// 		free(WAB[nx][ny]);
	// 		//delete[] WAB[nx][ny];
	// 	}
	// }
	// // Delete Y-Dimension Memory of WAB
	// for (int nx = 0; nx < num_u; nx++){
	// 	free(WAB[nx]);
	// 	//delete[] WAB[nx];
	// }
	// // Delete X-Dimesion Memory of WAB
	// free(WAB);
	// //delete[] WAB;

	// // Delete Time Dimension Memory of WSF
	// for (int nx = 0; nx < num_u; nx++) {
	// 	for (int ny = 0; ny < num_v; ny++) {
	// 		free(WSF[nx][ny]);
	// 	}
	// }
	// // Delete Y-Dimension Memory of WSF
	// for (int nx = 0; nx < num_u; nx++) {
	// 	free(WSF[nx]);
	// }
	// // Delete X-Dimesion Memory of WSF
	// free(WSF);
	free(data_type);
	fclose(fd);
}

void read_meteorological_data_GDAS(windab_gdas* WAB, windsf_gdas* WSF, int num_u, int num_v, int num_w, int num_t)
{
	char* debug;
	//scanf("%s",&debug);

	int X0 = 125;
	int Y0 = 35;

	int resolution = 1;

	float centerX = 127.0;
	float centerY = 37.5;

	char ch;
	char FileName[128];
	char inputString[1000];

	sprintf(FileName, "./input/gdas0204.txt");

	FILE* fd;
	fd = fopen(FileName, "r");
	int end;

	int time_info[4]; //	YY, MM, DD, TT
	int xidx, yidx, sigma_idx;
	char* data_type = (char*)malloc(4*sizeof(char));

	int loopcount = 0;
	int sigmacount = 0;
	int timecount = 0;

	int idx = 0;

	while (timecount < num_t) {

		//system("Pause");
		read_init_mdata(fd);
		//scanf("%s",debug);
		//read_prop(fd, time_info, &sigma_idx, data_type);

		///////////////////////
		// READ SURFACE DATA //
		///////////////////////

		while (loopcount < NUM_OF_DATA_TYPE_WSF) {
			//system("Pause");
			//printf("%p\n", &sigma_idx);
			read_prop_mdata(fd, time_info, &sigma_idx, data_type);
			time_info[3] /= 3;

			if(DEBUG_LCOUNT) printf("loopcount = %d\n", loopcount);

			if (strcmp(data_type, "PRSS") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].PRSS = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].PRSS);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "MSLP") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].MSLP = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].MSLP);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "UMOF") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].UMOF = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].UMOF);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "VMOF") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].VMOF = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].VMOF);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "TPP6") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].TPP6 = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].TPP6);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "SHTF") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].SHTF = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].SHTF);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "DSWF") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].DSWF = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].DSWF);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "RH2M") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].RH2M = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].RH2M);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "U10M") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].U10M = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].U10M);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "V10M") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].V10M = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].V10M);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "T02M") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].T02M = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].T02M);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "TCLD") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].TCLD = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].TCLD);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "PBLH") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)));
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)));
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].PBLH = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].PBLH);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "LHTF") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].LHTF = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].LHTF);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "CAPE") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].CAPE = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].CAPE);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "CINH") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].CINH = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].CINH);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "LISD") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].LISD = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].LISD);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "LIB4") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].LIB4 = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].LIB4);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "CPPA") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].CPPA = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].CPPA);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "SOLM") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].SOLM = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].SOLM);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "CSNO") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].CSNO = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].CSNO);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "CICE") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].CICE = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].CICE);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "CFZR") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].CFZR = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].CFZR);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "CRAI") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].CRAI = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].CRAI);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "TMPS") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].TMPS = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].TMPS);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "LCLD") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].LCLD = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].LCLD);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "MCLD") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].MCLD = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].MCLD);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "HCLD") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].HCLD = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].HCLD);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "SHGT") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].SHGT = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].SHGT);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}
			// else{
			// 	for (int i = 0; i < num_u * num_v; i++) {
			// 		end = fscanf(fd, "%s", &inputString);
			// 		end = fscanf(fd, "%s", &inputString);
			// 		end = fscanf(fd, "%s", &inputString);
			// 	}
			// 	ch = fgetc(fd);
			// 	ch = fgetc(fd);
			// 	ch = fgetc(fd);
			// 	ch = fgetc(fd);
			// 	//read_prop(fd, time_info, &sigma_idx, data_type);
			// 	loopcount++;
			// }
		}
		loopcount = 0;
		
		/////////////////////////////
		// READ 3-DIMENSIONAL DATA //
		/////////////////////////////

		while (sigmacount < num_w) {
			//system("Pause");
			while (loopcount < NUM_OF_DATA_TYPE_WAB) {
				//system("Pause");
				read_prop_mdata(fd, time_info, &sigma_idx, data_type);
				time_info[3] /= 3;

				if(DEBUG_LCOUNT) printf("sigmacount = %d\n", sigmacount);

	
				if (strcmp(data_type, "TEMP") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						idx = xidx*num_v*num_w*num_t + yidx*num_w*num_t + sigma_idx*num_t + time_info[3];
						WAB[idx].TEMP = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[idx].TEMP);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
				}
				else if (strcmp(data_type, "UWND") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						idx = xidx*num_v*num_w*num_t + yidx*num_w*num_t + sigma_idx*num_t + time_info[3];
						WAB[idx].UWND = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[idx].UWND);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
				}
				else if (strcmp(data_type, "VWND") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						idx = xidx*num_v*num_w*num_t + yidx*num_w*num_t + sigma_idx*num_t + time_info[3];
						WAB[idx].VWND = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[idx].VWND);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
				}
				else if (strcmp(data_type, "WWND") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						//printf("1111\n");
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						idx = xidx*num_v*num_w*num_t + yidx*num_w*num_t + sigma_idx*num_t + time_info[3];
						WAB[idx].WWND = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[idx].WWND);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
				}
				else if (strcmp(data_type, "RELH") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)) / resolution);
						end = fscanf(fd, "%s", &inputString);
						idx = xidx*num_v*num_w*num_t + yidx*num_w*num_t + sigma_idx*num_t + time_info[3];
						WAB[idx].RELH = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[idx].RELH);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
				}
				else if (strcmp(data_type, "HGTS") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						idx = xidx*num_v*num_w*num_t + yidx*num_w*num_t + sigma_idx*num_t + time_info[3];
						printf("idx = %d\n", idx);
						WAB[idx].HGTS = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[idx].HGTS);
						scanf("%c",&debug);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
					
					//printf("time = %d, sigma = %d\n", time_info[3], sigma_idx);
				}
				//printf("loopcount = %d\n", loopcount);
				// else{
				// 	for (int i = 0; i < num_u * num_v; i++) {
				// 		end = fscanf(fd, "%s", &inputString);
				// 		end = fscanf(fd, "%s", &inputString);
				// 		end = fscanf(fd, "%s", &inputString);
				// 	}
				// 	ch = fgetc(fd);
				// 	ch = fgetc(fd);
				// 	ch = fgetc(fd);
				// 	ch = fgetc(fd);
				// 	//read_prop(fd, time_info, &sigma_idx, data_type);
				// 	loopcount++;
				// }
				
				
			}
			loopcount = 0;
			sigmacount++;
			scanf("%c",&debug);
		}
		sigmacount = 0;
		timecount++;
		scanf("%c",&debug);
		//printf("time = %d, sigma = %d\n", time_info[3], sigma_idx);
		
	}

	printf("data\n");
	scanf("%c",&debug);
	free(data_type);
	printf("type\n");
	scanf("%c",&debug);
	fclose(fd);
}

void read_meteorological_data_GDAS_XY(windab_gdas* WAB, windsf_gdas* WSF, int num_u, int num_v, int num_w, int num_t)
{
	char* debug;
	//scanf("%s",&debug);

	int X0 = MINX;//121; //120.0; // minimum longitude of input meteorological data
	int Y0 = MINY;// minimum latitude of input meteorological data

	int resolution = 1;

	float centerX = XCEN;
	float centerY = YCEN;

	char ch;
	char FileName[128];
	char inputString[1000];

	sprintf(FileName, "./input/gdas0206.txt");

	FILE* fd;
	fd = fopen(FileName, "r");
	int end;

	int time_info[4]; //	YY, MM, DD, TT
	int xidx, yidx, sigma_idx;
	char* data_type = (char*)malloc(4*sizeof(char));

	int loopcount = 0;
	int sigmacount = 0;
	int timecount = 0;

	int idx = 0;

	while (timecount < num_t) {

		//system("Pause");
		read_init_mdata(fd);
		//scanf("%s",debug);
		//read_prop(fd, time_info, &sigma_idx, data_type);

		///////////////////////
		// READ SURFACE DATA //
		///////////////////////

		while (loopcount < NUM_OF_DATA_TYPE_WSF) {
			//system("Pause");
			//printf("%p\n", &sigma_idx);
			read_prop_mdata(fd, time_info, &sigma_idx, data_type);
			time_info[3] /= 3;

			if(DEBUG_LCOUNT) printf("loopcount = %d\n", loopcount);

			if (strcmp(data_type, "PRSS") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].PRSS = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].PRSS);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "MSLP") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].MSLP = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].MSLP);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "UMOF") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].UMOF = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].UMOF);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "VMOF") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].VMOF = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].VMOF);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "TPP6") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].TPP6 = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].TPP6);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "SHTF") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].SHTF = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].SHTF);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "DSWF") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].DSWF = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].DSWF);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "RH2M") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].RH2M = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].RH2M);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "U10M") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].U10M = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].U10M);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "V10M") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].V10M = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].V10M);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "T02M") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].T02M = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].T02M);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "TCLD") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].TCLD = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].TCLD);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "PBLH") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].PBLH = atof(inputString);
					//WSF[idx].PBLH = 10000;
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].PBLH);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "LHTF") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].LHTF = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].LHTF);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "CAPE") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].CAPE = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].CAPE);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "CINH") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].CINH = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].CINH);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "LISD") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].LISD = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].LISD);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "LIB4") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].LIB4 = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].LIB4);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "CPPA") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].CPPA = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].CPPA);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "SOLM") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].SOLM = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].SOLM);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "CSNO") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].CSNO = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].CSNO);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "CICE") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].CICE = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].CICE);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "CFZR") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].CFZR = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].CFZR);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "CRAI") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].CRAI = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].CRAI);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "TMPS") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].TMPS = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].TMPS);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "LCLD") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].LCLD = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].LCLD);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "MCLD") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].MCLD = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].MCLD);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "HCLD") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].HCLD = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].HCLD);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}

			else if (strcmp(data_type, "SHGT") == 0) {
				for (int i = 0; i < num_u * num_v; i++) {
					end = fscanf(fd, "%s", &inputString);
					xidx = (int)(abs(X0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					yidx = (int)(abs(Y0 - atof(inputString)) / resolution);
					end = fscanf(fd, "%s", &inputString);
					idx = xidx*num_v*num_t + yidx*num_t + time_info[3];
					WSF[idx].SHGT = atof(inputString);
					if(DEBUG_WDATA) printf("WSF[%d][%d][%d].%s = %f\n", xidx, yidx, time_info[3], data_type, WSF[idx].SHGT);
				}
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				ch = fgetc(fd);
				//read_prop(fd, time_info, &sigma_idx, data_type);
				loopcount++;
			}
			// else{
			// 	for (int i = 0; i < num_u * num_v; i++) {
			// 		end = fscanf(fd, "%s", &inputString);
			// 		end = fscanf(fd, "%s", &inputString);
			// 		end = fscanf(fd, "%s", &inputString);
			// 	}
			// 	ch = fgetc(fd);
			// 	ch = fgetc(fd);
			// 	ch = fgetc(fd);
			// 	ch = fgetc(fd);
			// 	//read_prop(fd, time_info, &sigma_idx, data_type);
			// 	loopcount++;
			// }
		}
		loopcount = 0;
		
		/////////////////////////////
		// READ 3-DIMENSIONAL DATA //
		/////////////////////////////

		while (sigmacount < num_w) {
			//system("Pause");
			while (loopcount < NUM_OF_DATA_TYPE_WAB) {
				//system("Pause");
				read_prop_mdata(fd, time_info, &sigma_idx, data_type);
				time_info[3] /= 3;

				if(DEBUG_LCOUNT) printf("sigmacount = %d\n", sigmacount);

	
				if (strcmp(data_type, "TEMP") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						idx = xidx*num_v*num_w*num_t + yidx*num_w*num_t + sigma_idx*num_t + time_info[3];
						WAB[idx].TEMP = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[idx].TEMP);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
				}
				else if (strcmp(data_type, "UWND") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						idx = xidx*num_v*num_w*num_t + yidx*num_w*num_t + sigma_idx*num_t + time_info[3];
						WAB[idx].UWND = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[idx].UWND);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
				}
				else if (strcmp(data_type, "VWND") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						idx = xidx*num_v*num_w*num_t + yidx*num_w*num_t + sigma_idx*num_t + time_info[3];
						WAB[idx].VWND = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[idx].VWND);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
				}
				else if (strcmp(data_type, "WWND") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						//printf("1111\n");
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						idx = xidx*num_v*num_w*num_t + yidx*num_w*num_t + sigma_idx*num_t + time_info[3];
						WAB[idx].WWND = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[idx].WWND);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
				}
				else if (strcmp(data_type, "RELH") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						idx = xidx*num_v*num_w*num_t + yidx*num_w*num_t + sigma_idx*num_t + time_info[3];
						WAB[idx].RELH = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[idx].RELH);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
				}
				else if (strcmp(data_type, "HGTS") == 0) {
					for (int i = 0; i < num_u * num_v; i++) {
						end = fscanf(fd, "%s", &inputString);
						xidx = (int)(abs(X0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						yidx = (int)(abs(Y0 - atof(inputString)));
						end = fscanf(fd, "%s", &inputString);
						idx = xidx*num_v*num_w*num_t + yidx*num_w*num_t + sigma_idx*num_t + time_info[3];
						//printf("idx = %d\n", idx);
						WAB[idx].HGTS = atof(inputString);
						if (DEBUG_WDATA) printf("WAB[%d][%d][%d][%d].%s = %f\n", xidx, yidx, sigma_idx, time_info[3], data_type, WAB[idx].HGTS);
						//scanf("%c",&debug);
					}
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					ch = fgetc(fd);
					//read_prop(fd, time_info, &sigma_idx, data_type);
					loopcount++;
					
					//printf("time = %d, sigma = %d\n", time_info[3], sigma_idx);
				}
				//printf("loopcount = %d\n", loopcount);
				// else{
				// 	for (int i = 0; i < num_u * num_v; i++) {
				// 		end = fscanf(fd, "%s", &inputString);
				// 		end = fscanf(fd, "%s", &inputString);
				// 		end = fscanf(fd, "%s", &inputString);
				// 	}
				// 	ch = fgetc(fd);
				// 	ch = fgetc(fd);
				// 	ch = fgetc(fd);
				// 	ch = fgetc(fd);
				// 	//read_prop(fd, time_info, &sigma_idx, data_type);
				// 	loopcount++;
				// }
				
				
			}
			loopcount = 0;
			sigmacount++;
			//scanf("%c",&debug);
		}
		sigmacount = 0;
		timecount++;
		//scanf("%c",&debug);
		//printf("time = %d, sigma = %d\n", time_info[3], sigma_idx);
		
	}

	printf("Meteorogical data have been sucessfully read!!", time_info[3], sigma_idx);

	free(data_type);
	fclose(fd);
}


void calculate_air_density_GDAS(windab_gdas* WAB, windsf_gdas* WSF, int num_u, int num_v, int num_w, int num_t){

	int idx3 = 0;
	int idx = 0;

	float pres_table[23] = {1000, 975, 950, 925, 900, 
		850, 800, 750, 700, 650,
		600, 550, 500, 450, 400,
		350, 300, 250, 200, 150,
		100, 50, 20};

	for(int nx=0; nx<num_u; nx++){
		for(int ny=0; ny<num_v; ny++){
			for(int nt=0; nt<num_t; nt++){

				idx3 = nx*num_v*num_t + ny*num_t + nt;
				WSF[idx3].rho = 100*WSF[idx3].PRSS/WSF[idx3].T02M/287.04;
				WSF[idx3].FRICTION_VELOCITY = sqrt(sqrt((WSF[idx3].UMOF)*(WSF[idx3].UMOF)+(WSF[idx3].VMOF)*(WSF[idx3].VMOF))/WSF[idx3].rho);
				if (DEBUG_DENSITY) {
					//printf("WSF[%d][%d][%d].rho = %f\n", nx, ny, nt, WSF[idx3].rho);
					//printf("WSF[%d][%d][%d].friction_vel = %f\n", nx, ny, nt, WSF[idx3].FRICTION_VELOCITY);
				} 

			}

			for(int nz=0; nz<num_w; nz++){
				for(int nt=0; nt<num_t; nt++){
					idx = nx*num_v*num_w*num_t + ny*num_w*num_t + nz*num_t + nt;
					WAB[idx].rho = 100 * pres_table[nz] / WAB[idx].TEMP / 287.04;
				}
			}

			for(int nz=0; nz<num_w-1; nz++){
				for(int nt=0; nt<num_t; nt++){
					idx = nx*num_v*num_w*num_t + ny*num_w*num_t + nz*num_t + nt;
					WAB[idx].drho = (WAB[idx+num_t].rho-WAB[idx].rho)/(WAB[idx+num_t].HGTS-WAB[idx].HGTS);
					if (DEBUG_DENSITY) {
						printf("WAB[%d][%d][%d][%d].rho = %f\n", nx, ny, nz, nt, WAB[idx].rho);
						printf("WAB[%d][%d][%d][%d].drho = %f\n", nx, ny, nz, nt, WAB[idx].drho);
					} 
				}
			}

		}
	}

	if (DEBUG_DENSITY) scanf("%d", &idx3);
}


void calculate_sigma_GDAS(windab_gdas* WAB, windsf_gdas* WSF, int num_u, int num_v, int num_w, int num_t){

	int idx3 = 0;
	int idx = 0;

	for(int nx=0; nx<num_u; nx++){
		for(int ny=0; ny<num_v; ny++){
			for(int nz=0; nz<num_w; nz++){
				for(int nt=0; nt<num_t; nt++){

					idx3 = nx*num_v*num_t + ny*num_t + nt;
					idx = nx*num_v*num_w*num_t + ny*num_w*num_t + nz*num_t + nt;

					WAB[idx].SIGU = 4.0*WSF[idx3].FRICTION_VELOCITY*WSF[idx3].FRICTION_VELOCITY*pow(1-WAB[idx].HGTS/WSF[idx3].PBLH,3/2);
					WAB[idx].SIGV = 5.0*WSF[idx3].FRICTION_VELOCITY*WSF[idx3].FRICTION_VELOCITY*pow(1-WAB[idx].HGTS/WSF[idx3].PBLH,3/2);
					WAB[idx].SIGW = 1.7*WSF[idx3].FRICTION_VELOCITY*WSF[idx3].FRICTION_VELOCITY*pow(1-WAB[idx].HGTS/WSF[idx3].PBLH,3/2);

				}
			}
		}
	}

	for(int nx=0; nx<num_u; nx++){
		for(int ny=0; ny<num_v; ny++){
			for(int nz=0; nz<num_w-1; nz++){
				for(int nt=0; nt<num_t; nt++){

					idx = nx*num_v*num_w*num_t + ny*num_w*num_t + nz*num_t + nt;

					WAB[idx].DSIGW = (WAB[idx+num_t].SIGW-WAB[idx].SIGW)/(WAB[idx+num_t].HGTS-WAB[idx].HGTS);

				}
			}
		}
	}

	for(int nx=0; nx<num_u; nx++){
		for(int ny=0; ny<num_v; ny++){
			for(int nz=0; nz<num_w-1; nz++){
				for(int nt=0; nt<num_t; nt++){

					idx = nx*num_v*num_w*num_t + ny*num_w*num_t + nz*num_t + nt;
					idx3 = nx*num_v*num_t + ny*num_t + nt;

					if (DEBUG_SIG) {

						printf("pow = %f\n", pow(1-WAB[idx].HGTS/WSF[idx3].PBLH,3/2));
						
						printf("WAB[%d][%d][%d][%d].SIGU = %f\n", nx, ny, nz, nt, WAB[idx].SIGU);
						printf("WAB[%d][%d][%d][%d].SIGV = %f\n", nx, ny, nz, nt, WAB[idx].SIGV);
						printf("WAB[%d][%d][%d][%d].SIGW = %f\n", nx, ny, nz, nt, WAB[idx].SIGW);
						printf("WAB[%d][%d][%d][%d].DSIGW = %f\n", nx, ny, nz, nt, WAB[idx].DSIGW);
					} 

				}
			}
		}
	}

	if (DEBUG_SIG) scanf("%d", &idx);
}


void copy_pblh(windsf_gdas* WSF, float* pblh, int num_u, int num_v, int num_t){

	int idx3 = 0;

	for(int nx=0; nx<num_u; nx++){
		for(int ny=0; ny<num_v; ny++){
			for(int nt=0; nt<num_t; nt++){

				idx3 = nx*num_v*num_t + ny*num_t + nt;

				pblh[idx3] = WSF[idx3].PBLH;

				if (DEBUG_pblh) {

					printf("pblh[%d][%d][%d] = %f\n", nx, ny, nt, pblh[idx3]);
					printf("WSF[%d][%d][%d].PBLH = %f\n", nx, ny, nt, WSF[idx3].PBLH);

				} 

			}

		}
	}

}

int count_CFD_data(double* input_min)
{
	char ch;
	char FileName[128];
	char inputString[1000];

	if(IS3D){
		//sprintf(FileName, "./input/ansys_output_3D.txt");
		sprintf(FileName, "./input/export.csv");
	}
	else{
		sprintf(FileName, "./input/ansys_output.txt");
	}

	FILE* fd;
	fd = fopen(FileName, "r");
	int end;

	int idx = 0;

	for(int i=0; i<47; i++)	{
		end=fscanf(fd,"%s",&inputString);
		//printf("%s !!\n",inputString);
	}

	int j = 0;

	input_min[0] = 100.0;
	input_min[1] = 100.0;
	input_min[2] = 100.0;
	input_min[3] = -100.0;
	input_min[4] = -100.0;
	input_min[5] = -100.0;

	while(1){

		end=fscanf(fd,"%s",&inputString);
		if(end==-1) break;
		j = 0;
		while(inputString[j]) j++;
		if(strcmp(&inputString[j-1],",")==0) inputString[j-1]=NULL;
		if(input_min[0]>atof(inputString)) input_min[0] = atof(inputString);
		if(input_min[3]<atof(inputString)) input_min[3] = atof(inputString);
		//printf("xmin = %f\n", input_min[0]);

		end=fscanf(fd,"%s",&inputString);
		j = 0;
		while(inputString[j]) j++;
		if(strcmp(&inputString[j-1],",")==0) inputString[j-1]=NULL;
		if(input_min[1]>atof(inputString)) input_min[1] = atof(inputString);
		if(input_min[4]<atof(inputString)) input_min[4] = atof(inputString);
		//printf("ymin = %f\n", input_min[1]);

		if(IS3D){
			end=fscanf(fd,"%s",&inputString);
			j = 0;
			while(inputString[j]) j++;
			if(strcmp(&inputString[j-1],",")==0) inputString[j-1]=NULL;
			if(input_min[2]>atof(inputString)) input_min[2] = atof(inputString);
			if(input_min[5]<atof(inputString)) input_min[5] = atof(inputString);
			//printf("zmin = %f\n", input_min[2]);
		}

		//scanf("%c\n", &ch);

		end=fscanf(fd,"%s",&inputString);
		end=fscanf(fd,"%s",&inputString);
		end=fscanf(fd,"%s",&inputString);
		end=fscanf(fd,"%s",&inputString);
		end=fscanf(fd,"%s",&inputString);

		idx++;
	}

	printf("count = %d\n", idx);

	return idx;
}

void read_CFD_data(cfd_data_2d* cfd_data, int counting, Real* xmin_r, Real* xmax_r, Real* xspan_r, Real* ymin_r, Real* ymax_r, Real* yspan_r)
{
	char ch;
	char FileName[128];
	char inputString[1000];

	sprintf(FileName, "./input/ansys_output.txt");

	FILE* fd;
	fd = fopen(FileName, "r");
	int end;

	Real xmin, xmin2, xmax, ymin, ymin2, ymax;

	int idx = 0;
	int debug;

	while(1){
		end=fscanf(fd,"%s",&inputString);
		//printf("%s\n",inputString);
		if(strcmp(inputString,"***")==0) break;
	}

	end=fscanf(fd,"%s",&inputString);
	cfd_data[0].x = atof(inputString);
	end=fscanf(fd,"%s",&inputString);
	cfd_data[0].y = atof(inputString);
	end=fscanf(fd,"%s",&inputString);
	end=fscanf(fd,"%s",&inputString);
	cfd_data[0].conc = atof(inputString);
	end=fscanf(fd,"%s",&inputString);
	cfd_data[0].e_turb = atof(inputString);
	end=fscanf(fd,"%s",&inputString);
	cfd_data[0].k_turb = atof(inputString);
	end=fscanf(fd,"%s",&inputString);
	cfd_data[0].u = atof(inputString);
	end=fscanf(fd,"%s",&inputString);
	cfd_data[0].v = atof(inputString);
	// end=fscanf(fd,"%s",&inputString);
	// if(strcmp(inputString,"null")==0) cfd_data[0].yplus = 0;
	// else cfd_data[0].yplus = atof(inputString);

	xmin = cfd_data[0].x;
	xmin2 = cfd_data[0].x;
	xmax = cfd_data[0].x;
	ymin = cfd_data[0].y;
	ymin2 = cfd_data[0].y;
	ymax = cfd_data[0].y;

	for(int i=1; i<counting; i++){
		end=fscanf(fd,"%s",&inputString);
		cfd_data[i].x = atof(inputString);
		end=fscanf(fd,"%s",&inputString);
		cfd_data[i].y = atof(inputString);
		end=fscanf(fd,"%s",&inputString);
		end=fscanf(fd,"%s",&inputString);
		cfd_data[i].conc = atof(inputString);
		//printf("%f\n", cfd_data[i].conc);
		end=fscanf(fd,"%s",&inputString);
		cfd_data[i].e_turb = atof(inputString);
		end=fscanf(fd,"%s",&inputString);
		cfd_data[i].k_turb = atof(inputString);
		end=fscanf(fd,"%s",&inputString);
		cfd_data[i].u = atof(inputString);
		end=fscanf(fd,"%s",&inputString);
		cfd_data[i].v = atof(inputString);
		// end=fscanf(fd,"%s",&inputString);
		// if(strcmp(inputString,"null")==0) cfd_data[i].yplus = 0;
		// else cfd_data[i].yplus = atof(inputString);

		//if(abs(cfd_data[i].u)<1e-8&&abs(cfd_data[i].y-0.5)>1e-8&&abs(cfd_data[i].y)>1e-8) printf("u=0 at %f, %f\n", cfd_data[i].x, cfd_data[i].y);

		if(cfd_data[i].x < xmin) {
			//xmin2 = xmin;
			xmin = cfd_data[i].x;
		}
		else if(cfd_data[i].x <= xmin2) xmin2 = cfd_data[i].x;
		else if(abs(xmin2-xmin)<1e-8 && cfd_data[i].x < xmax) xmin2 = cfd_data[i].x;
		else if(cfd_data[i].x > xmax){
			if(abs(xmin2-xmin)<1e-8){
				xmin2 = cfd_data[i].x;
				xmax = cfd_data[i].x;
			}
			else xmax = cfd_data[i].x;
		}

		if(cfd_data[i].y < ymin) {
			//ymin2 = ymin;
			ymin = cfd_data[i].y;
		}
		else if(cfd_data[i].y <= ymin2) ymin2 = cfd_data[i].y;
		else if(abs(ymin2-ymin)<1e-8 && cfd_data[i].y < ymax) ymin2 = cfd_data[i].y;
		else if(cfd_data[i].y > ymax){
			if(abs(ymin2-ymin)<1e-8){
				ymin2 = cfd_data[i].y;
				ymax = cfd_data[i].y;
			}
			else ymax = cfd_data[i].y;
		}

	}

	*xmin_r = 0.0;//xmin;
	*xmax_r = xmax;
	*xspan_r = 0.01*SIZ;//(xmin2-xmin )*2;

	*ymin_r = ymin;
	*ymax_r = ymax;
	*yspan_r = 0.01*SIZ;



	// for(int xidx=90; xidx<110; xidx++){
	// 	for(int yidx=30; yidx<45; yidx++){
	// 		printf("(%d, %d) = %f\n", xidx, yidx, cfd_data[xidx*67+yidx].u);
	// 	}
	// }


	// scanf("%d", &debug);


	 printf("%f, %f, %f\n", xmin, xmax, xmin2-xmin);
	 printf("%f, %f, %f\n", ymin, ymax, ymin2-ymin);
	 scanf("%d", &debug);

}

void read_CFD_data_3D(cfd_data_2d* cfd_data, int counting, Real* xmin_r, Real* xmax_r, Real* xspan_r, Real* ymin_r, Real* ymax_r, Real* yspan_r, Real* zmin_r, Real* zmax_r, Real* zspan_r)
{
	char ch;
	char FileName[128];
	char inputString[1000];

	sprintf(FileName, "./input/ansys_output_3D.txt");

	FILE* fd;
	fd = fopen(FileName, "r");
	int end;

	Real xmin, xmin2, xmax, ymin, ymin2, ymax, zmin, zmin2, zmax;

	int idx = 0;
	int debug;
	double rounding = pow(10, Rdigit+2);

	while(1){
		end=fscanf(fd,"%s",&inputString);
		//printf("%s\n",inputString);
		if(strcmp(inputString,"***")==0) break;
	}

	end=fscanf(fd,"%s",&inputString);
	cfd_data[0].x = atof(inputString);
	end=fscanf(fd,"%s",&inputString);
	cfd_data[0].y = atof(inputString);
	end=fscanf(fd,"%s",&inputString);
	cfd_data[0].z = atof(inputString);
	end=fscanf(fd,"%s",&inputString);
	cfd_data[0].conc = atof(inputString);
	end=fscanf(fd,"%s",&inputString);
	cfd_data[0].e_turb = atof(inputString);
	end=fscanf(fd,"%s",&inputString);
	cfd_data[0].k_turb = atof(inputString);
	end=fscanf(fd,"%s",&inputString);
	cfd_data[0].u = atof(inputString);
	end=fscanf(fd,"%s",&inputString);
	cfd_data[0].v = atof(inputString);
	end=fscanf(fd,"%s",&inputString);
	cfd_data[0].w = atof(inputString);
	// end=fscanf(fd,"%s",&inputString);
	// if(strcmp(inputString,"null")==0) cfd_data[0].yplus = 0;
	// else cfd_data[0].yplus = atof(inputString);

	xmin = round(cfd_data[0].x*rounding);
	xmin2 = xmin+1;
	xmax = xmin2+1;
	ymin = round(cfd_data[0].y*rounding);
	ymin2 = ymin+1;
	ymax = ymin2+1;
	zmin = round(cfd_data[0].z*rounding);
	zmin2 = zmin+1;
	zmax = zmin2+1;

	for(int i=1; i<counting; i++){
		end=fscanf(fd,"%s",&inputString);
		cfd_data[i].x = atof(inputString);
		end=fscanf(fd,"%s",&inputString);
		cfd_data[i].y = atof(inputString);
		end=fscanf(fd,"%s",&inputString);
		cfd_data[i].z = atof(inputString);
		end=fscanf(fd,"%s",&inputString);
		cfd_data[i].conc = atof(inputString);
		end=fscanf(fd,"%s",&inputString);
		cfd_data[i].e_turb = atof(inputString);
		end=fscanf(fd,"%s",&inputString);
		cfd_data[i].k_turb = atof(inputString);
		end=fscanf(fd,"%s",&inputString);
		cfd_data[i].u = atof(inputString);
		end=fscanf(fd,"%s",&inputString);
		cfd_data[i].v = atof(inputString);
		end=fscanf(fd,"%s",&inputString);
		cfd_data[i].w = atof(inputString);
		// end=fscanf(fd,"%s",&inputString);
		// if(strcmp(inputString,"null")==0) cfd_data[i].yplus = 0;
		// else cfd_data[i].yplus = atof(inputString);
		//printf("%f\n", cfd_data[i].w);

		//if(abs(cfd_data[i].u)<1e-8&&abs(cfd_data[i].y-0.5)>1e-8&&abs(cfd_data[i].y)>1e-8) printf("u=0 at %f, %f\n", cfd_data[i].x, cfd_data[i].y);
    
		if(round(cfd_data[i].x*rounding) < xmin) {
			xmin2 = xmin;
			xmin = round(cfd_data[i].x*rounding);
		}
		else if( (round(cfd_data[i].x*rounding) > xmin)&&(round(cfd_data[i].x*rounding) < xmin2)) xmin2 = round(cfd_data[i].x*rounding);
		else if(round(cfd_data[i].x*rounding) > xmax) xmax = round(cfd_data[i].x*rounding);

		if(round(cfd_data[i].y*rounding) < ymin) {
			ymin2 = ymin;
			ymin = round(cfd_data[i].y*rounding);
		}
		else if((round(cfd_data[i].y*rounding) > ymin)&&(round(cfd_data[i].y*rounding)) < ymin2) ymin2 = round(cfd_data[i].y*rounding);
		else if(round(cfd_data[i].y*rounding) > ymax) ymax = round(cfd_data[i].y*rounding);

		if(round(cfd_data[i].z*rounding) < zmin) {
			zmin2 = zmin;
			zmin = round(cfd_data[i].z*rounding);
		}
		else if((round(cfd_data[i].z*rounding) > zmin)&&(round(cfd_data[i].z*rounding) <= zmin2)) zmin2 = round(cfd_data[i].z*rounding);
		else if(round(cfd_data[i].z*rounding) > zmax) zmax = round(cfd_data[i].z*rounding);

		// printf("xmin = %f, xmin2 = %f, xmax = %f\n", xmin, xmin2, xmax);
		// printf("ymin = %f, ymin2 = %f, ymax = %f\n", ymin, ymin2, ymax);
		
	}

	// *xmin_r = 0.0;//xmin;
	// *xmax_r = xmax;
	// *xspan_r = 0.01*SIZ;//(xmin2-xmin )*2;

	// *ymin_r = ymin;
	// *ymax_r = ymax;
	// *yspan_r = 0.01*SIZ;

	// *xmin_r = 0.0;//xmin;
	// *xmax_r = 10.0;
	// *xspan_r = 0.2;//(xmin2-xmin )*2;

	// *ymin_r = 0.0;
	// *ymax_r = 10.0;
	// *yspan_r = 0.2;

	// *zmin_r = 0.0;
	// *zmax_r = 5.0;
	// *zspan_r = 0.2;

	*xmin_r = 0.0;//xmin;
	*xmax_r = 1.0;
	*xspan_r = 0.009;//(xmin2-xmin )*2;

	*ymin_r = 0.0;
	*ymax_r = 0.25;
	*yspan_r = 0.009;

	*zmin_r = 0.0;
	*zmax_r = 0.25;
	*zspan_r = 0.009;


	// printf("%f, %f, %f\n", xmin/rounding, xmax/rounding, (xmin2-xmin)/rounding);
	// printf("%f, %f, %f\n", ymin/rounding, ymax/rounding, (ymin2-ymin)/rounding);
	// printf("%f, %f, %f\n", zmin/rounding, zmax/rounding, (zmin2-zmin)/rounding);
	// scanf("%d", &debug);

}

void read_CFD_data_3D_2(cfd_data_2d* cfd_data, int counting, double* input_min)
{
	char ch;
	char FileName[128];
	char inputString[1000];

	sprintf(FileName, "./input/export.csv");

	FILE* fd;
	fd = fopen(FileName, "r");
	int end, j;
	int debug;

	for(int i=0; i<47; i++)	{
		end=fscanf(fd,"%s",&inputString);
	}

	for(int i=0; i<counting; i++){

		end=fscanf(fd,"%s",&inputString);
		//printf("%s ?\n",inputString);
		if(end==-1) break;
		j = 0;
		while(inputString[j]) j++;
		if(strcmp(&inputString[j-1],",")==0) inputString[j-1]=NULL;
		cfd_data[i].x = atof(inputString)-input_min[0];

		end=fscanf(fd,"%s",&inputString);
		j = 0;
		while(inputString[j]) j++;
		if(strcmp(&inputString[j-1],",")==0) inputString[j-1]=NULL;
		cfd_data[i].y = atof(inputString)-input_min[1];

		if(IS3D){
			end=fscanf(fd,"%s",&inputString);
			j = 0;
			while(inputString[j]) j++;
			if(strcmp(&inputString[j-1],",")==0) inputString[j-1]=NULL;
			cfd_data[i].z = atof(inputString)-input_min[2];
		}

		end=fscanf(fd,"%s",&inputString);
		j = 0;
		while(inputString[j]) j++;
		if(strcmp(&inputString[j-1],",")==0) inputString[j-1]=NULL;
		cfd_data[i].e_turb = atof(inputString);

		end=fscanf(fd,"%s",&inputString);
		j = 0;
		while(inputString[j]) j++;
		if(strcmp(&inputString[j-1],",")==0) inputString[j-1]=NULL;
		cfd_data[i].k_turb = atof(inputString);

		end=fscanf(fd,"%s",&inputString);
		j = 0;
		while(inputString[j]) j++;
		if(strcmp(&inputString[j-1],",")==0) inputString[j-1]=NULL;
		cfd_data[i].u = atof(inputString);

		end=fscanf(fd,"%s",&inputString);
		j = 0;
		while(inputString[j]) j++;
		if(strcmp(&inputString[j-1],",")==0) inputString[j-1]=NULL;
		cfd_data[i].v = atof(inputString);

		end=fscanf(fd,"%s",&inputString);
		j = 0;
		while(inputString[j]) j++;
		if(strcmp(&inputString[j-1],",")==0) inputString[j-1]=NULL;
		cfd_data[i].w = atof(inputString);

	}

}


void write_cfd_data(cfd_mesh* cfd, cfd_data_2d* cfd_data, int counting, Real xmin, Real xmax, Real xspan, Real ymin, Real ymax, Real yspan, Real zmin, Real zmax, Real zspan){
	
	
	int numx = round((xmax-xmin)/xspan);
	int numy = round((ymax-ymin)/yspan);
	int numz;

	if(IS3D){
		numz = round((zmax-zmin)/zspan);
	}
	else{
		numz = 1;
	}

	int xidx;
	int yidx;
	int zidx;
	int debug;

	// printf("xmax = %f, xmin = %f, xspan = %f, numx = %d\n", xmax, xmin, xspan, numx);
	// printf("ymax = %f, ymin = %f, yspan = %f, numy = %d\n", ymax, ymin, yspan, numy);
	// scanf("%d", &debug);

	
	for(int i=0; i<counting; i++){
		xidx = floor((cfd_data[i].x-xmin)/(xspan)+0.00001*SIZ);
		if (xidx==round((xmax)/xspan)) xidx = round((xmax)/xspan)-1;
		if (xidx<0) xidx = 0;
		yidx = floor((cfd_data[i].y-ymin)/(yspan)+0.00001*SIZ);
		if (yidx==round((ymax)/yspan)) yidx = round((ymax)/yspan)-1;
		if (yidx<0) yidx = 0;
		if(IS3D){
			zidx = floor((cfd_data[i].z-zmin)/(zspan)+0.00001*SIZ);
			if (zidx==round((zmax)/zspan)) zidx = round((zmax)/zspan)-1;
			if (zidx<0) zidx = 0;
		}
		//printf("xidx = %d, yidx = %d, zidx = %d\n", xidx, yidx, zidx);


		// if(cfd_data[i].x-float(xidx*xspan)<-1e-6){
		// 	printf("(%d, %d)\n", xidx, yidx);
		// 	printf("x = %f, xleft = %f, err = %1.11f\n", cfd_data[i].x, float(xidx*xspan), float(xidx*xspan)-cfd_data[i].x);
		// }
		// if(cfd_data[i].x-float((xidx+1)*xspan)>1e-6){
		// 	printf("(%d, %d)\n", xidx, yidx);
		// 	printf("x = %f, xright = %f, err = %1.11f\n", cfd_data[i].x, float((xidx+1)*xspan), cfd_data[i].x-float((xidx+1)*xspan));
		// }
		// if(cfd_data[i].y-float(yidx*yspan)<-1e-6){
		// 	printf("(%d, %d)\n", xidx, yidx);
		// 	printf("y = %f, ydown = %f, err = %1.11f\n", cfd_data[i].y, float(yidx*yspan), float(yidx*yspan)-cfd_data[i].y);
		// }
		// if(cfd_data[i].y-float((yidx+1)*yspan)>1e-6){
		// 	printf("(%d, %d)\n", xidx, yidx);
		// 	printf("y = %f, yup = %f, err = %1.11f\n", cfd_data[i].y, float((yidx+1)*yspan), float((yidx+1)*yspan)-cfd_data[i].y);
		// }

		if(IS3D){
			cfd[xidx*numy*numz+yidx*numz+zidx].e_turb += cfd_data[i].e_turb;
			cfd[xidx*numy*numz+yidx*numz+zidx].k_turb += cfd_data[i].k_turb;
			cfd[xidx*numy*numz+yidx*numz+zidx].u += cfd_data[i].u;
			cfd[xidx*numy*numz+yidx*numz+zidx].v += cfd_data[i].v;
			cfd[xidx*numy*numz+yidx*numz+zidx].w += cfd_data[i].w;
			//cfd[xidx*numy*numz+yidx*numz+zidx].conc += cfd_data[i].conc;
			cfd[xidx*numy*numz+yidx*numz+zidx].n++;
		}
		else{
			cfd[xidx*numy+yidx].e_turb += cfd_data[i].e_turb;
			cfd[xidx*numy+yidx].k_turb += cfd_data[i].k_turb;
			cfd[xidx*numy+yidx].u += cfd_data[i].u;
			cfd[xidx*numy+yidx].v += cfd_data[i].v;
			// cfd[xidx*numy+yidx].conc += cfd_data[i].conc;
			cfd[xidx*numy+yidx].n++;
		}

		//cfd[xidx*numy+yidx].yplus = cfd_data[i].yplus;
		if(xidx>numx) {
			printf("Warning!! x, xidx = %d, numx = %d, x = %f\n", xidx, numx, cfd_data[i].x);
			//scanf("%d",&debug);
		}
		if(yidx>numy) {
			printf("Warning!! y, yidx = %d, numy = %d, y = %f\n", yidx, numy, cfd_data[i].y);
			//scanf("%d",&debug);
		}
		if(zidx>numz) {
			printf("Warning!! z, zidx = %d, numz = %d, z = %f\n", zidx, numz, cfd_data[i].z);
			//scanf("%d",&debug);
		}
		//printf("x=%d/%d, y=%d/%d, z=%d/%d\n", xidx, numx, yidx, numy, zidx, numz);
		//printf("max = %d, idx = %d\n", counting, xidx*numy*numz+yidx*numz+zidx);
		//printf("k_turb = %f\n", cfd[xidx*numy*numz+yidx*numz+zidx].k_turb);
		//printf("cfd_data[%d][%d].k_turb = %f\n", xidx, yidx, cfd_data[i].k_turb);

		//if(abs(cfd[xidx*numy+yidx].u)<1e-8) printf("(%d, %d), %d\n", xidx, yidx, xidx*numy+yidx);
		//if(abs(cfd_data[i].u)<1e-8&&abs(cfd_data[i].y-0.5)>1e-8&&abs(cfd_data[i].y)>1e-8) printf("u=0 at %f, %f\n", cfd_data[i].x, cfd_data[i].y);
	}


	// for(int i=0; i<numx-1; i++){
	// 	for(int j=0; j<numy-1; j++){
	// 		printf("%1.2f ", cfd[i*numy+j].u);
	// 	}
	// 	printf("\n");
	// }

	//printf("numx = %d, numy = %d\n", numx, numy);

	// scanf("%d", &debug);

	// for(int i=0; i<numx; i++){
	// 	for(int j=0; j<numy; j++){
	// 		if(abs(cfd[i*numy+j].u)<1e-8) printf("u=0 at %d, %d, %d\n", i, j, i*numy+j);
	// 		//printf("cfd[%d][%d].u = %f\n", i, j, cfd[i*numy+j].u);
	// 	}
	// }

	//scanf("%d", &debug);
}

void write_cfd_data_avg(cfd_mesh* cfd, int counting, Real xmin, Real xmax, Real xspan, Real ymin, Real ymax, Real yspan, Real zmin, Real zmax, Real zspan){
	
	
	int numx = round((xmax-xmin)/xspan);
	int numy = round((ymax-ymin)/yspan);
	int numz;
	
	if(IS3D){
		numz = round((zmax-zmin)/zspan);
	}
	else{
		numz = 1;
	}

	int xidx, yidx, zidx;
	int debug;
	int check=0;

	int i;

	for(i=0; i<numx*numy*numz; i++){

		//printf("cfd[i].u = %f, cfd[i].n = %d\n", cfd[i].u, cfd[i].n);

		if(cfd[i].n==0) {
			cfd[i].n=1;
			// printf("[%d] = %f, %f, %f, %f, %d\n", i, cfd[i].e_turb, cfd[i].k_turb, cfd[i].u, cfd[i].v, cfd[i].n);
			// printf("WARNING!\n");
			// scanf("%d", &debug);
		}
		else{
			if(IS3D){
				cfd[i].e_turb /= float(cfd[i].n);
				cfd[i].k_turb /= float(cfd[i].n);
				cfd[i].u /= float(cfd[i].n);
				cfd[i].v /= float(cfd[i].n);
				cfd[i].w /= float(cfd[i].n);
				//cfd[i].conc /= float(cfd[i].n);
				check += cfd[i].n;
			}
			else{
				cfd[i].e_turb /= float(cfd[i].n);
				cfd[i].k_turb /= float(cfd[i].n);
				cfd[i].u /= float(cfd[i].n);
				cfd[i].v /= float(cfd[i].n);

				//cfd[i].conc /= float(cfd[i].n);
				check += cfd[i].n;
			}
		}
		//printf("counting = %d, check = %d\n", numx*numy*numz, i);
		//printf("cfd[%d].n = %d\n", i, cfd[i].n);
		//printf("%d\n", numx*numy*numz);

		//if(cfd[i].u>0.4||cfd[i].u<0.2) printf("Warning!\n");
		//cfd[xidx*numy+yidx].yplus = cfd_data[i].yplus;
		//printf("cfd[%d][%d].k_turb = %f\n", xidx, yidx, cfd[xidx*numy+yidx].k_turb);
		//if(abs(cfd[xidx*numy+yidx].u)<1e-8) printf("(%d, %d), %d\n", xidx, yidx, xidx*numy+yidx);
		//if(abs(cfd_data[i].u)<1e-8&&abs(cfd_data[i].y-0.5)>1e-8&&abs(cfd_data[i].y)>1e-8) printf("u=0 at %f, %f\n", cfd_data[i].x, cfd_data[i].y);
	}

	printf("cfd_data_avg finished!!\n\n\n");

	if(counting!=check){
		printf("Warning!!\n");
		printf("counting = %d, check = %d\n", counting, check);
	}
	// printf("counting = %d, check = %d\n", counting, check);
	// printf("numx = %d, numy = %d, i=%d\n", numx, numy, i);
	// scanf("%d", &debug);

	int val;
	char FileName_vtk[256];
	
	FILE*outFile_vtk;

	if(IS3D){
		sprintf(FileName_vtk,"./interpolation/cfd_density_3D.txt");
		outFile_vtk=fopen(FileName_vtk,"wt");
		for(int i=0;i<numx;i++){	
			//fprintf(outFile_vtk,"%d\t",i);
			for(int j=0;j<numy;j++){
				for(int k=0;k<numz;k++){
					fprintf(outFile_vtk,"%f\t",cfd[i*numy*numz+j*numz+k].conc);
				}
				fprintf(outFile_vtk,"\n");
			}					
			fprintf(outFile_vtk,"\n");	
		}
	}
	else{
		sprintf(FileName_vtk,"./interpolation/cfd_density.txt");
		outFile_vtk=fopen(FileName_vtk,"wt");
		for(int i=0;i<numx;i++){	
			fprintf(outFile_vtk,"%d\t",i);
			for(int j=0;j<numy;j++){
				fprintf(outFile_vtk,"%f\t",cfd[i*numy+j].conc);
			}					
			fprintf(outFile_vtk,"\n");	
		}
		fclose(outFile_vtk);
	}

}
