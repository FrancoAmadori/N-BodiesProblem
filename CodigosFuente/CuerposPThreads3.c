
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <stdio.h>
#include <math.h>
#include <sys/time.h>
#include <pthread.h>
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

typedef struct fuerza fuerza_t;
struct fuerza{
	double x;
	double y;
	double z;
};


double *fuerza_totalX,*fuerza_totalY, *fuerza_totalZ;
double toroide_alfa;
double toroide_theta;
double toroide_incremento;
double toroide_lado;
double toroide_r;
double toroide_R;

cuerpo_t *cuerpos;
int delta_tiempo = 1.0f; //Intervalo de tiempo, longitud de un paso
int pasos;
int N;
int T;

fuerza_t **fuerza_parcial;
pthread_barrier_t sinc;

//
// Funciones para Algoritmo de gravitacion
//

void calcFuerzas(int tid){
    double dif_X, dif_Y, dif_Z;
    double dist;
    double F;
	int cuerpo1, cuerpo2;

	for(cuerpo1 = tid; cuerpo1 < N-1 ; cuerpo1+=T){
		for (cuerpo2=(cuerpo1+1); cuerpo2 < N; cuerpo2++){	
			
			dif_X = cuerpos[cuerpo2].px - cuerpos[cuerpo1].px;
			dif_Y = cuerpos[cuerpo2].py - cuerpos[cuerpo1].py;
			dif_Z = cuerpos[cuerpo2].pz - cuerpos[cuerpo1].pz;
			
			dist = sqrt(dif_X*dif_X + dif_Y*dif_Y + dif_Z*dif_Z);
			if (dist < DIST_EPS) 
				continue;
			F = (G*cuerpos[cuerpo1].masa*cuerpos[cuerpo2].masa)/(dist*dist);

			dif_X *= F;
			dif_Y *= F;
			dif_Z *= F;

			fuerza_parcial[tid][cuerpo1].x += dif_X;
			fuerza_parcial[tid][cuerpo1].y += dif_Y;
			fuerza_parcial[tid][cuerpo1].z += dif_Z;
			
			fuerza_parcial[tid][cuerpo2].x -= dif_X;
			fuerza_parcial[tid][cuerpo2].y -= dif_Y;
			fuerza_parcial[tid][cuerpo2].z -= dif_Z;
			
		}
	}
}

void calcMov(int tid){
    int posI = (tid * N) / T;
	int posF = ((tid + 1) * N) / T;
	int id;
	for (int i=posI; i<posF; i++){
		for (id=0; id<T ; id++){
			fuerza_totalX[i]+=fuerza_parcial[id][i].x;
			fuerza_totalY[i]+=fuerza_parcial[id][i].y;
			fuerza_totalZ[i]+=fuerza_parcial[id][i].z;
			fuerza_parcial[id][i].x=0;
			fuerza_parcial[id][i].y=0;
			fuerza_parcial[id][i].z=0;
		}
	}
	for(int cuerpo = posI; cuerpo<posF ; cuerpo++){

        fuerza_totalX[cuerpo] *= 1/cuerpos[cuerpo].masa;
        fuerza_totalY[cuerpo] *= 1/cuerpos[cuerpo].masa;
        fuerza_totalZ[cuerpo] *= 1/cuerpos[cuerpo].masa;

        cuerpos[cuerpo].vx += fuerza_totalX[cuerpo]*delta_tiempo;
        cuerpos[cuerpo].vy += fuerza_totalY[cuerpo]*delta_tiempo;
        cuerpos[cuerpo].vz += fuerza_totalZ[cuerpo]*delta_tiempo;

        cuerpos[cuerpo].px += cuerpos[cuerpo].vx *delta_tiempo;
        cuerpos[cuerpo].py += cuerpos[cuerpo].vy *delta_tiempo;
        cuerpos[cuerpo].pz += cuerpos[cuerpo].vz *delta_tiempo;

        fuerza_totalX[cuerpo] = 0.0;
		fuerza_totalY[cuerpo] = 0.0;
		fuerza_totalZ[cuerpo] = 0.0;

    }
}

void* rutinaThread(void *arg){
    int tid = *(int*)arg;
	for(int paso=0; paso<pasos; paso++){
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

        fuerza_totalX[cuerpo] = 0.0;
		fuerza_totalY[cuerpo] = 0.0;
		fuerza_totalZ[cuerpo] = 0.0;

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
	free(cuerpos);
	free(fuerza_totalX);
	free(fuerza_totalY);
	free(fuerza_totalZ);
	for (int i=0;i<T;i++){
		free(fuerza_parcial[i]);
	}
	free(fuerza_parcial);
}

int main(int argc, char * argv[]) {
    
	if (argc < 5){
		printf("Ejecutar: %s <nro. de cuerpos> <DT> <pasos> <cantidad de Threads>\n",argv[0]);
		return -1;
	}
	
	N = atoi(argv[1]);
	delta_tiempo = atof(argv[2]);
	pasos = atoi(argv[3]);
	T = atoi(argv[4]);

    pthread_t myThreads[T];
    int threads_ids[T];
	fuerza_parcial = (fuerza_t**)malloc(sizeof(fuerza_t*)*T);
	for (int i=0;i<T;i++){
		fuerza_parcial[i] = (fuerza_t*)malloc(sizeof(fuerza_t)*N);
	}

	cuerpos = (cuerpo_t*)malloc(sizeof(cuerpo_t)*N);
	fuerza_totalX = (double*)malloc(sizeof(double)*N);
	fuerza_totalY = (double*)malloc(sizeof(double)*N);
	fuerza_totalZ = (double*)malloc(sizeof(double)*N);

    inicializarCuerpos(cuerpos,N);
	//inicializo fuerzas parciales
	for (int tid =0; tid<T; tid++){
		for (int i=0; i<N ; i++){
				fuerza_parcial[tid][i].x=0.0;
				fuerza_parcial[tid][i].y=0.0;
				fuerza_parcial[tid][i].z=0.0;
			}
	}
    pthread_barrier_init(&sinc,NULL,T);
    int id;
    tIni = dwalltime(); 
    for (id=0;id<T;id++){
        threads_ids[id]=id;
        pthread_create(&myThreads[id], NULL, &rutinaThread, (void*)&threads_ids[id]);
    }
    for (id=0;id<T;id++){
    	pthread_join(myThreads[id],NULL);
    }

	tFin =	dwalltime();
    pthread_barrier_destroy(&sinc);
	tTotal = tFin - tIni;
	
	printf("Tiempo en segundos: %f\n",tTotal);

	finalizar();
    return(0);

}