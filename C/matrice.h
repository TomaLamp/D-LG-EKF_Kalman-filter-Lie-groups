#ifndef MATRICE_H
#define MATRICE_H

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>

#define INDEX(m, r, c) ((m)->data[(r) * (m)->colonne + (c)])
#define CREATE_VECT(vect, size) {.taille = size, .data = vect}
#define CREATE_MAT(mat, rows, cols) {.ligne = rows, .colonne = cols, .data = mat}

#define INIT_MAT(name, l, c) \
    double name##_data[(l)*(c)]; \
    Matrix name = {.ligne = (l), .colonne = (c), .data = name##_data}
#define INIT_VECT(name, size) \
    double name##_data[size]; \
    Vector name = {.taille = (size), .data = name##_data}

#define true 1
#define false 0
#define bool int

typedef struct Matrix_s{
    uint8_t ligne;
    uint8_t colonne;
    double* data;
}Matrix;

typedef struct Vector_s{
    uint16_t taille;
    double* data;
}Vector;

//Vector method
extern Vector *VectNul(unsigned int taille, Vector *out);
extern Vector *createVect(const double *tab, unsigned int taille, Vector *out);
//extern void AfficherVect(const Vector *tab);
extern double Norm(const Vector *vect);
extern Vector *SommeVect(const Vector *vect1, const Vector *vect2, Vector *out);
extern double ProductScalaire(const Vector *vect1, const Vector *vect2);
extern Vector *ProductVect(const Vector *vect1, double scalaire, Vector *out);
extern Vector *BlockVect(Vector *tab[], int taille, Vector *out);
extern Vector *subVect(const Vector *vect, int debut, int fin, Vector *out);
extern Matrix *VectToMat(const Vector *vect, char sens, Matrix *out);

//Matrix method
extern void AfficherMat(const Matrix *tab);
extern Matrix *Zero(int ligne, int colonne, Matrix *out);
extern Matrix *Identity(int taille, Matrix *out);
extern Matrix *Product(const Matrix *mat, double scalaire, Matrix *out);
extern Matrix *Transpose(const Matrix *mat, Matrix *out);
extern Matrix *createMatrix(double *tab, unsigned int ligne, unsigned int colonne, Matrix *out);
extern Matrix *ProductMatrix(const Matrix *mat1, const Matrix *mat2, Matrix *out);
extern Matrix *ProductMatrixMultiple(Matrix *tab[], int taille, Matrix *out);
extern Matrix *SommeMatrix(const Matrix *mat1, const Matrix *mat2, Matrix *out);
extern Vector *ProductMatrixVector(const Matrix *mat, const Vector *vect, char sens, Vector *out);
extern Matrix *SommeMatrixMultiple(Matrix *tab[], int taille, Matrix *out);
extern double Trace(const Matrix *mat);
extern Matrix *copyMatrix(const Matrix *mat, Matrix *out);
extern Matrix *BlockMat(Matrix *tab[], int taille, char sens, Matrix *out);
extern Matrix *subMatrix(const Matrix *mat, int debutLigne, int finLigne, int debutCol, int finCol, Matrix *out);
extern Matrix *Inverse(const Matrix *mat, Matrix *out);
extern double det(const Matrix *mat);
extern int isNear(const Matrix *mat1, const Matrix *mat2);
extern Matrix *MatPow(const Matrix *mat, uint16_t expos, Matrix *out);
extern void formatMatrixName(const char *prefix, const char *rawTag, char *out);

#endif