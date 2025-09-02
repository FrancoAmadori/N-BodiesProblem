
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <stdio.h>
#include <math.h>
#include <sys/time.h>
#include <pthread.h>
#include <mpi.h>
//
// Para tiempo de ejecucion
//

double dwalltime()
{
	double sec;
	struct timeval tv;

	gettimeofday(&tv,NULL);
	sec = tv.tv_sec + tv.tv_usec/1000000.0;
	return sec;
}

double tIni, tFin, tTotal;

//
// Constantes para Algoritmo de gravitacion
//
#define PI (3.141592653589793)
const double G = 6.673e-11;
#define ESTRELLA 0
#define POLVO 1
#define H2 2 //Hidrogeno molecular
const double DIST_EPS = 1e-6;
// ===============
// ===== CPU =====
// ===============

//
// Estructuras y variables para Algoritmo de gravitacion
//
typedef struct cuerpo cuerpo_t;
struct cuerpo{
	double masa;
	double px;
	double py;
	double pz;
	double vx;
	double vy;
	double vz;
	double r;
	double g;
	double b;
	int cuerpo;
};

double *fuerza_totalX,*fuerza_totalY, *fuerza_totalZ;
double toroide_alfa;
double toroide_theta;
double toroide_incremento;
double toroide_lado;
double toroide_r;
double toroide_R;

typedef struct fuerza fuerza_t;
struct fuerza{
	double x;
	double y;
	double z;
};

fuerza_t **fuerza_local; // Matriz de fuerzas locales
cuerpo_t *cuerpos_local;
cuerpo_t *cuerpos = NULL;
cuerpo_t *cuerpos_recv;
fuerza_t *fuerza_remota;
int delta_tiempo = 1.0f; //Intervalo de tiempo, longitud de un paso
int pasos;
int N;
int T;
int N_local;
int rank, size, req;
pthread_barrier_t sinc;
//
// Funciones para Algoritmo de gravitacion
//

void calcFuerzas(int tid){
    MPI_Status status;
	int cuerpo1, cuerpo2;
    double dist;
	double dif_X, dif_Y, dif_Z;
    double F;
	//Envio de cuerpos a proceso con menor rank
	if ((tid == 0)&&(rank == 1)){
		MPI_Send(cuerpos_local, N_local * sizeof(cuerpo_t), MPI_BYTE, 0, 0, MPI_COMM_WORLD);
	}
	//Recepcion de cuerpos de proceso con mayor rank
	if ((tid == 0)&&(rank == 0)){
		MPI_Recv(cuerpos_recv, N_local * sizeof(cuerpo_t), MPI_BYTE, 1, 0, MPI_COMM_WORLD, &status);
	}
	pthread_barrier_wait(&sinc);
	// Calculo de fuerzas entre cuerpos locales (por Stripes)
	for(cuerpo1 = tid; cuerpo1 < N_local-1 ; cuerpo1+=T){
		for (cuerpo2=(cuerpo1+1); cuerpo2 < N_local; cuerpo2++){	
			
			dif_X = cuerpos_local[cuerpo2].px - cuerpos_local[cuerpo1].px;
			dif_Y = cuerpos_local[cuerpo2].py - cuerpos_local[cuerpo1].py;
			dif_Z = cuerpos_local[cuerpo2].pz - cuerpos_local[cuerpo1].pz;
			
			dist = sqrt(dif_X*dif_X + dif_Y*dif_Y + dif_Z*dif_Z);
			if (dist < DIST_EPS) 
				continue;
			
			F = (G*cuerpos_local[cuerpo1].masa*cuerpos_local[cuerpo2].masa)/(dist*dist);

			dif_X *= F;
			dif_Y *= F;
			dif_Z *= F;

			fuerza_local[tid][cuerpo1].x += dif_X;
			fuerza_local[tid][cuerpo1].y += dif_Y;
			fuerza_local[tid][cuerpo1].z += dif_Z;
			
			fuerza_local[tid][cuerpo2].x -= dif_X;
			fuerza_local[tid][cuerpo2].y -= dif_Y;
			fuerza_local[tid][cuerpo2].z -= dif_Z;
			
		}
	}
	// Calculo de fuerzas entre cuerpos locales y cuerpos recibidos
	if (rank==0){
		int posI= (tid * N_local) / T;
		int posF= ((tid + 1) * N_local) / T;
		for(cuerpo1=0; cuerpo1<N_local; cuerpo1++){
			for(int cuerpo2=posI; cuerpo2<posF; cuerpo2++){
				dif_X = cuerpos_recv[cuerpo2].px - cuerpos_local[cuerpo1].px;
				dif_Y = cuerpos_recv[cuerpo2].py - cuerpos_local[cuerpo1].py;
				dif_Z = cuerpos_recv[cuerpo2].pz - cuerpos_local[cuerpo1].pz;

				dist = sqrt(dif_X*dif_X + dif_Y*dif_Y + dif_Z*dif_Z);
				if (dist < DIST_EPS) 
					continue;

				F = (G*cuerpos_local[cuerpo1].masa*cuerpos_recv[cuerpo2].masa)/(dist*dist);

				dif_X *= F;
				dif_Y *= F;
				dif_Z *= F;

				fuerza_local[tid][cuerpo1].x += dif_X;
				fuerza_local[tid][cuerpo1].y += dif_Y;
				fuerza_local[tid][cuerpo1].z += dif_Z;

				fuerza_remota[cuerpo2].x -= dif_X;
				fuerza_remota[cuerpo2].y -= dif_Y;
				fuerza_remota[cuerpo2].z -= dif_Z;
			}
		}
	}
	//Envio de fuerzas remotas al proceso con rank mayor
	if ((tid == 0)&&(rank == 0)){
		MPI_Send(fuerza_remota, N_local * sizeof(fuerza_t), MPI_BYTE, 1, 1, MPI_COMM_WORLD);
	}
	//Recepcion de fuerzas remotas del proceso con rank menor
	if ((tid == 0)&&(rank == 1)){
		MPI_Recv(fuerza_remota, N_local * sizeof(fuerza_t), MPI_BYTE, 0, 1, MPI_COMM_WORLD, &status);
	}
	pthread_barrier_wait(&sinc);
	//Suma de fuerzas remotas a las fuerzas locales
	if (rank == 1){
		int posI= (tid * N_local) / T;
		int posF= ((tid + 1) * N_local) / T;
		for (int i=posI; i<posF; i++){
			fuerza_local[tid][i].x += fuerza_remota[i].x;
			fuerza_local[tid][i].y += fuerza_remota[i].y;
			fuerza_local[tid][i].z += fuerza_remota[i].z;
		}
	}
	// Reinicio de fuerzas remotas
	if (rank == 0){
		int posI= (tid * N_local) / T;
		int posF= ((tid + 1) * N_local) / T;
		for (int i=posI; i<posF; i++){
			fuerza_remota[i].x = 0.0;
			fuerza_remota[i].y = 0.0;
			fuerza_remota[i].z = 0.0;
		}
	}
	pthread_barrier_wait(&sinc);
	// Suma de fuerzas locales de todos los hilos (Stripes)
	for (int cuerpo = tid; cuerpo < N_local; cuerpo += T)
	{	
		for (int id = 0; id < T; id++)
		{
			fuerza_totalX[cuerpo] += fuerza_local[id][cuerpo].x;
			fuerza_totalY[cuerpo] += fuerza_local[id][cuerpo].y;
			fuerza_totalZ[cuerpo] += fuerza_local[id][cuerpo].z;
			fuerza_local[id][cuerpo].x = 0.0;
			fuerza_local[id][cuerpo].y = 0.0;
			fuerza_local[id][cuerpo].z = 0.0;
		}
	}
}

void calcMov(int tid){
    int cuerpo;
	int posI= (tid * N_local) / T;
	int posF= ((tid + 1) * N_local) / T;
	for(cuerpo = posI; cuerpo<posF ; cuerpo++){

        fuerza_totalX[cuerpo] *= 1/cuerpos_local[cuerpo].masa;
        fuerza_totalY[cuerpo] *= 1/cuerpos_local[cuerpo].masa;
        fuerza_totalZ[cuerpo] *= 1/cuerpos_local[cuerpo].masa;

        cuerpos_local[cuerpo].vx += fuerza_totalX[cuerpo]*delta_tiempo;
        cuerpos_local[cuerpo].vy += fuerza_totalY[cuerpo]*delta_tiempo;
        cuerpos_local[cuerpo].vz += fuerza_totalZ[cuerpo]*delta_tiempo;

        cuerpos_local[cuerpo].px += cuerpos_local[cuerpo].vx *delta_tiempo;
        cuerpos_local[cuerpo].py += cuerpos_local[cuerpo].vy *delta_tiempo;
        cuerpos_local[cuerpo].pz += cuerpos_local[cuerpo].vz *delta_tiempo;

        fuerza_totalX[cuerpo] = 0.0;
		fuerza_totalY[cuerpo] = 0.0;
		fuerza_totalZ[cuerpo] = 0.0;

    }
}

void* rutinaThread(void *arg){
    int tid = *(int*)arg;

    for (int paso=0; paso<pasos; paso++){
		calcFuerzas(tid);
		pthread_barrier_wait(&sinc);
		calcMov(tid);
		pthread_barrier_wait(&sinc);
	}
    pthread_exit(NULL);
}

void inicializarEstrella(cuerpo_t *cuerpo,int i,double n){

    cuerpo->masa = 0.001*8;

        if ((toroide_alfa + toroide_incremento) >=2*M_PI){
            toroide_alfa = 0;
            toroide_theta += toroide_incremento;
        }else{
            toroide_alfa+=toroide_incremento;
        }

	cuerpo->px = (toroide_R + toroide_r*cos(toroide_alfa))*cos(toroide_theta);
	cuerpo->py = (toroide_R + toroide_r*cos(toroide_alfa))*sin(toroide_theta);
	cuerpo->pz = toroide_r*sin(toroide_alfa);

    cuerpo->vx = 0.0;
	cuerpo->vy = 0.0;
	cuerpo->vz = 0.0;

		cuerpo->r = 1.0; //(double )rand()/(RAND_MAX+1.0);
		cuerpo->g = 1.0; //(double )rand()/(RAND_MAX+1.0);
		cuerpo->b = 1.0; //(double )rand()/(RAND_MAX+1.0);
}

void inicializarPolvo(cuerpo_t *cuerpo,int i,double n){

    cuerpo->masa = 0.001*4;
	
        if ((toroide_alfa + toroide_incremento) >=2*M_PI){
            toroide_alfa = 0;
            toroide_theta += toroide_incremento;
        }else{
            toroide_alfa+=toroide_incremento;
        }

	cuerpo->px = (toroide_R + toroide_r*cos(toroide_alfa))*cos(toroide_theta);
	cuerpo->py = (toroide_R + toroide_r*cos(toroide_alfa))*sin(toroide_theta);
	cuerpo->pz = toroide_r*sin(toroide_alfa);
	
	cuerpo->vx = 0.0;
	cuerpo->vy = 0.0;
	cuerpo->vz = 0.0;
    
	cuerpo->r = 1.0; //(double )rand()/(RAND_MAX+1.0);
	cuerpo->g = 0.0; //(double )rand()/(RAND_MAX+1.0);
	cuerpo->b = 0.0; //(double )rand()/(RAND_MAX+1.0);
}

void inicializarH2(cuerpo_t *cuerpo,int i,double n){

    cuerpo->masa = 0.001;

	if ((toroide_alfa + toroide_incremento) >=2*M_PI){
            toroide_alfa = 0;
            toroide_theta += toroide_incremento;
	}else{
            toroide_alfa+=toroide_incremento;
	}

	cuerpo->px = (toroide_R + toroide_r*cos(toroide_alfa))*cos(toroide_theta);
	cuerpo->py = (toroide_R + toroide_r*cos(toroide_alfa))*sin(toroide_theta);
	cuerpo->pz = toroide_r*sin(toroide_alfa);

	cuerpo->vx = 0.0;
	cuerpo->vy = 0.0;
	cuerpo->vz = 0.0;

	cuerpo->r = 1.0; //(double )rand()/(RAND_MAX+1.0);
	cuerpo->g = 1.0; //(double )rand()/(RAND_MAX+1.0);
	cuerpo->b = 1.0; //(double )rand()/(RAND_MAX+1.0);
}

void inicializarCuerpos(cuerpo_t *cuerpos,int N){
int cuerpo;
double n = N;

	toroide_alfa = 0.0;
	toroide_theta = 0.0;
	toroide_lado = sqrt(N);
	toroide_incremento = 2*M_PI / toroide_lado;
	toroide_r = 1.0;
	toroide_R = 2*toroide_r;
	
	srand(time(NULL));

	for(cuerpo = 0; cuerpo < N; cuerpo++){

		cuerpos[cuerpo].cuerpo = (rand() %3);

		if (cuerpos[cuerpo].cuerpo == ESTRELLA){
			inicializarEstrella(&cuerpos[cuerpo],cuerpo,n);
		}else if (cuerpos[cuerpo].cuerpo == POLVO){
			inicializarPolvo(&cuerpos[cuerpo],cuerpo,n);
		}else if (cuerpos[cuerpo].cuerpo == H2){
			inicializarH2(&cuerpos[cuerpo],cuerpo,n);
		}

	}

		cuerpos[0].masa = 2.0e2;
	    cuerpos[0].px = 0.0;
		cuerpos[0].py = 0.0;
		cuerpos[0].pz = 0.0;
		cuerpos[0].vx = -0.000001;
		cuerpos[0].vy = -0.000001;
		cuerpos[0].vz = 0.0;

		cuerpos[1].masa = 1.0e1;
	    cuerpos[1].px = -1.0;
		cuerpos[1].py = 0.0;
		cuerpos[1].pz = 0.0;
		cuerpos[1].vx = 0.0;
		cuerpos[1].vy = 0.0001;
		cuerpos[1].vz = 0.0;
}


void finalizar(void){
	for (int i=0; i<T ;i++){
		free(fuerza_local[i]);
	}
	free(fuerza_local);
	free(fuerza_totalX);
	free(fuerza_totalY);
	free(fuerza_totalZ);
	free(cuerpos_local);
	free(cuerpos_recv);
	free(fuerza_remota);
	
}

int main(int argc, char * argv[]) {
	
    MPI_Init_thread(&argc, &argv, MPI_THREAD_MULTIPLE, &req);
	
	MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	MPI_Comm_size(MPI_COMM_WORLD, &size);

	if (argc < 5){
		printf("Ejecutar: %s <nro. de cuerpos> <DT> <pasos> <cantidad de Threads>\n",argv[0]);
		MPI_Finalize();
		return -1;
	}
	
	N = atoi(argv[1]);
	delta_tiempo = atof(argv[2]);
	pasos = atoi(argv[3]);
	T = atoi(argv[4]);
	N_local= N/size;

    pthread_t myThreads[T];
    int threads_ids[T];
	
	
	fuerza_totalX = malloc(sizeof(double)*N_local);
	fuerza_totalY = malloc(sizeof(double)*N_local);
	fuerza_totalZ = malloc(sizeof(double)*N_local);
	//Inicializacion de fuerzas totales	
	for (int i=0; i<N_local; i++){
		fuerza_totalX[i] = 0.0;
		fuerza_totalY[i] = 0.0;
		fuerza_totalZ[i] = 0.0;
	}
	fuerza_local = malloc(sizeof(fuerza_t*) * T);

	cuerpos_recv = malloc(sizeof(cuerpo_t) * N_local);
	fuerza_remota = malloc(sizeof(fuerza_t) * N_local);
	if (rank==0){
		for (int i = 0; i < N_local; i++)
		{
			fuerza_remota[i] = (fuerza_t){0,0,0};
		}
	}
	for (int i=0; i<T; i++){
		fuerza_local[i] = malloc(sizeof(fuerza_t) * N_local);
	}
	// Inicializacion de fuerzas locales
	for(int j=0; j<T; j++){
		for (int k = 0; k<N_local; k++){
			fuerza_local[j][k] = (fuerza_t){0,0,0};
		}
	}
	cuerpos_local = malloc(sizeof(cuerpo_t)*N_local);
	
	if (rank==0){
		cuerpos = malloc(sizeof(cuerpo_t)*N);
    	inicializarCuerpos(cuerpos,N);
	}
	
	MPI_Scatter(cuerpos, N_local * sizeof(cuerpo_t), MPI_BYTE, cuerpos_local, N_local * sizeof(cuerpo_t), MPI_BYTE, 0, MPI_COMM_WORLD);

    pthread_barrier_init(&sinc,NULL,T);
    int id;
    if (rank==0)
		tIni = dwalltime();

	for (id=0; id<T ; id++){
		threads_ids[id] = id;
		pthread_create(&myThreads[id], NULL, rutinaThread, &threads_ids[id]);
	}
	for (id=0; id<T ; id++){
		pthread_join(myThreads[id],NULL);
	}
	MPI_Gather(cuerpos_local, N_local * sizeof(cuerpo_t), MPI_BYTE, cuerpos, N_local * sizeof(cuerpo_t), MPI_BYTE, 0, MPI_COMM_WORLD);
	if (rank==0)
		tFin =	dwalltime();
    pthread_barrier_destroy(&sinc);
	if (rank==0){
		tTotal = tFin - tIni;
		printf("Tiempo en segundos: %f\n",tTotal);
	}
	if (rank==0){
		free(cuerpos);
	}	
	finalizar();
	MPI_Finalize();
    return(0);

}