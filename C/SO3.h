#ifndef SO3_H
#define SO3_H


#include "matrice.h"
#define M_PI       3.14159265358979323846

extern Matrix *cross(Vector *vectR3, Matrix *matso3);
extern bool is_SO3(Matrix *mat);
extern bool is_so3(Matrix *mat);
extern Matrix *Hat_SO3(Vector *vectR3, Matrix *matso3);
extern Matrix *Exp_SO3(Matrix *matso3, Matrix *matSO3);
extern Matrix *Exp_Hat_SO3(Vector *vectR3, Matrix *matSO3);
extern Vector *vee_SO3(Matrix *matso3, Vector *vectR3);
extern Matrix *Log_SO3(Matrix *matSO3, Matrix *matso3);
extern Vector *Log_vee_SO3(Matrix *matSO3, Vector *vectR3);
extern Vector *Adj_SO3(Matrix *matSO3, Vector *scalTeta, Vector *out);
extern Matrix *BoxPlus_SO3(Matrix *mat1, Vector *vectR3, Matrix *out);
extern Matrix *OPlus_SO3(Matrix *mat1, Vector *vectR3, Matrix *out);
extern Vector *BoxMinus_SO3(Matrix *mat1, Matrix *mat2, Vector *out);
extern Vector *OMinus_SO3(Matrix *mat1, Matrix *mat2, Vector *out);
extern Matrix *Jl_SO3(Vector *vectR3, Matrix *Jacobian);
extern Matrix *Jr_SO3(Vector *vectR3, Matrix *jacobian);
extern int export_SO3_diagnostic(const char *outputTag);


#endif