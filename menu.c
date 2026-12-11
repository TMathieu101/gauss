#include <stdio.h>
#include <stdlib.h>
void getData(char* filename, int* dim, float*** A, float**b);
void displayMat(float **mat, int dim);
void freeMat(float **mat, int dim);
void displayResult(int dim, float **A, float *b, float *x);
void triangularize(int dim, float **A, float *b);
float * gauss(int dim, float **A, float *b);
void displayTrans(float **mat, int dim);
void getChoice(int * choix);
void execChoice(int dim, float **A, float *b, float *x, int choix);
void displayDatas(int dim, float **A, float *b, float *x);

int main() {
	printf("Ce programme permet d'opérer sur une matrice.\n");
// Données
	int dim = 0, infinite = 1, choix = -1;
	float **A=NULL, *b=NULL, *x=NULL;
	getData("data/data0.txt", &dim, &A, &b);

// Entrée de choix et éxecution
	displayDatas(dim, A, b, x);
	while(infinite == 1) {
		getChoice(&choix);
		execChoice(dim, A, b, x, choix);
	}

// Libération mémoire
	free(x);
	free(b);
	freeMat(A, dim);
	return 0;
}

float determinant(int dim, float ** A) {
	float rep = 0;
	int tdim = dim;
	while (tdim > 2) {
		int i = 0;
		for(int j = 0; j < dim; j++) {
			int coeff = ((i+j) % 2 == 0) ? 1 : -1;
			rep += coeff; // À changer
		}
		tdim--;
	}
	return rep;
}

float determinant_dim2(float ** A) {
	return A[0][0]*A[1][1]-A[0][1]*A[1][0];
}

void execChoice(int dim, float **A, float *b, float *x, int choix) {
	if(choix == 0) {
		printf("\n\t\t\tMerci d'avoir utiliser le programme ! Bye...\n");
		exit(EXIT_SUCCESS);
	} else if (choix == 1) {
		printf("\nDéveloppement en cours, merci de revenir plus tard...\n");
	} else if(choix == 2) {
		x = gauss(dim, A, b);
		displayResult(dim, A, b, x);
	} else if(choix == 3) {
		printf("\n========== Transposée de A ==========");
		displayTrans(A, dim);
		printf("=====================================\n");
	}
}

void displayDatas(int dim, float **A, float *b, float *x) {
	printf("\nD'après les données du fichier, voici la matrice A :\n");
	displayMat(A, dim);
    printf("\net b :\n");
    for (int i = 0; i < dim; i++) {
        printf("%.1f\n", b[i]);
    }
}

void getChoice(int * choix) {
	printf("\nChoisissez ce que vous voulez faire : \n");
	printf("\t1. Calculer le déterminant de A\n");
	printf("\t2. Résoudre Ax = b avec la méthode de Gauss\n");
	printf("\t3. Afficher la transposition de A\n");
	printf("\n\t0. Quitter le programme\n");
	printf("\nTapez votre choix : ");
	scanf("%d", choix);
}

void triangularize(int dim, float **A, float *b) {
	for(int k = 0; k < dim; k++) {
		for(int i = k+1; i < dim; i++) {
			for(int j = k+1; j < dim
			; j++) {
				A[i][j] = A[i][j] - (A[i][k]/A[k][k])*A[k][j];
			}
			b[i] = b[i] - (A[i][k]/A[k][k])*b[k];
			A[i][k] = 0;
		}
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
	float *x = (float*)malloc(dim*sizeof(float));
	triangularize(dim, tA, tb);
	for(int i = dim - 1; i >= 0; i--) {
		float s = 0;
		for(int j = i+1; j < dim; j++) {
			s += tA[i][j]*x[j];
		}
		x[i] = (1/tA[i][i])*(tb[i] - s);
	}
	free(tb);
	freeMat(tA, dim);
	return x;
}

void displayResult(int dim, float **A, float *b, float *x) {
    printf("\n========== Resolution de Ax=b avec la méthode de Gauss ==========\n");
    printf("Pour Ax = b, voici le resultat, x :\n");
    for (int i = 0; i < dim; i++) {
        printf("%.1f\n", x[i]);
    }
    printf("=================================================================\n");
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

void displayTrans(float **mat, int dim) {
    if (mat == NULL || dim <= 0) {
		printf("Matrice nulle ou introuvable !\n");
        return;
    }
    for (int j = 0; j < dim; j++) {
        for (int i = 0; i < dim; i++) {
            printf("%.1f ", mat[i][j]);
        }
        printf("\n");
    }
}

void displayMat(float **mat, int dim) {
    if (mat == NULL || dim <= 0) {
		printf("Matrice nulle ou introuvable !\n");
        return;
    }
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            printf("%.1f ", mat[i][j]);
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
