#include <stdio.h>
#include <stdlib.h>
#include <math.h>
void getData(char* filename, int* dim, float*** A, float**b);
void displayMat(float **mat, int dim);
void freeMat(float **mat, int dim);
void displayResult(int dim, float **A, float *b, float *x);
void triangularize(int *P, int dim, float **A, float *b);
float * gauss(int dim, float **A, float *b);
void triangSolver(int *P, int dim, float **A, float *b, float *x);

int main() {
	printf("Résolution de système linéraire par la méthode de Gauss\n");
// Données
	int dim = 0;
	float **A=NULL, *b=NULL, *x=NULL;
	getData("data/data0.txt", &dim, &A, &b);
	displayMat(A, dim);

// Calcul de la solution
	x = gauss(dim, A, b);

// Affichage du résultat
	displayResult(dim, A, b, x);

// Libération mémoire
	free(x);
	free(b);
	freeMat(A, dim);
	return 0;
}

void triangularize(int *P, int dim, float **A, float *b) {
	for(int k = 0; k < dim - 1; k++) {
		
		// Max
		int piv = k, t = 0;
		for(int t = k + 1; t < dim; t++) {
			if(fabs(A[P[piv]][k]) < fabs(A[P[t]][k])) {
				piv = t;
			}
		}

		// Echange de lignes
		t      = P[k];
		P[k]   = P[piv];
		P[piv] = t;
		
		for(int i = k + 1; i < dim; i++) {
			for(int j = k + 1; j < dim; j++) {
				A[P[i]][j] = A[P[i]][j] - (A[P[i]][k]/A[P[k]][k])*A[P[k]][j];
			}
			b[P[i]] = b[P[i]] - (A[P[i]][k]/A[P[k]][k])*b[P[k]];
			A[P[i]][k] = 0;
		}
	}
	printf("\nAprès triangularisation, voici la matrice problème :\n");
	displayMat(A, dim);
}

void triangSolver(int *P, int dim, float **A, float *b, float *x) {
	for(int i = dim - 1; i >= 0; i--) {
		float s = 0;
		for(int j = i + 1; j < dim; j++) {
			s += A[P[i]][j] * x[j];
		}
		x[i] = (1.0f / A[P[i]][i]) * (b[P[i]] - s);
	}
}

float * gauss(int dim, float **A, float *b) {
	float **tA = (float **)malloc(dim * sizeof(float *));
	float *tb = (float *)malloc(dim * sizeof(float));
	for (int i = 0; i < dim; i++) {
		tA[i] = (float *)malloc(dim * sizeof(float));
		for (int j = 0; j < dim; j++) {
			tA[i][j] = A[i][j];
		}
		tb[i] = b[i];
	}
	int*P = malloc(dim*sizeof(int));
	for(int i=0; i<dim; i++) P[i] = i;
	float *x = (float*)malloc(dim*sizeof(float));
	triangularize(P, dim, tA, tb);
	triangSolver(P, dim, tA, tb, x);
	free(P);
	free(tb);
	freeMat(tA, dim);
	return x;
}

void displayResult(int dim, float **A, float *b, float *x) {
    printf("\nPour Ax = b, avec A :\n");
    displayMat(A, dim);

    printf("\net b :\n");
    for (int i = 0; i < dim; i++) {
        printf("%.1f\n", b[i]);
    }

    printf("\n, voici le resultat :\n");
    for (int i = 0; i < dim; i++) {
        printf("%.1f\n", x[i]);
    }
}

void freeMat(float **mat, int dim) {
    if (mat == NULL) {
		printf("Matrice nulle donnée.\n");
        return;
    }
    for (int i = 0; i < dim; i++) {
        if (mat[i] != NULL) {
            free(mat[i]);
            mat[i] = NULL;
        }
    }
    free(mat);
    mat = NULL;
}

void displayMat(float **mat, int dim) {
    if (mat == NULL || dim <= 0) {
		printf("Matrice nulle ou introuvable !\n");
        return;
    }
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            printf("\t%.1f", mat[i][j]);
        }
        printf("\n");
    }
}

void getData(char* filename, int* dim, float*** A, float** b) {
	int tdim = 0;
	float **tA=NULL, *tb=NULL;
	FILE *pf = NULL;
	if((pf = fopen(filename, "r")) != NULL) {
		fscanf(pf, "%d", &tdim);
		tA = (float **)malloc(tdim*sizeof(float*));
		for(int i = 0; i < tdim; i++) {
			tA[i] = (float *)malloc(tdim*sizeof(float));
			for(int j = 0; j < tdim; j++) fscanf(pf, "%f", &tA[i][j]);
		}
		tb = (float *)malloc(tdim*sizeof(float));
		for(int i = 0; i < tdim; i++) {
			fscanf(pf, "%f", &tb[i]);
		}
		*dim = tdim;
		*A = tA;
		*b = tb;
		fclose(pf);
	} else {
		fprintf(stderr, "Erreur : Le fichier contenant les données ne peut être lu.\n");
		exit(EXIT_FAILURE);
	}
}
