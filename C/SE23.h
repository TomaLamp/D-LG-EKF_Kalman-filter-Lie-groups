#ifndef SE23_H
#define SE23_H

#include "SO3.h"
#define M_PI       3.14159265358979323846

extern bool is_SE23(const Matrix *mat);
extern bool is_se23(const Matrix *mat);
extern Matrix *Hat_SE23(const Vector *vectR9, Matrix *matse23);
extern Matrix *Exp_SE23(const Matrix *matse23, Matrix *matSE23);
extern Matrix *Exp_Hat_SE23(const Vector *VectR9, Matrix *matSE23);
extern Matrix *Log_SE23(const Matrix *matSE23, Matrix *matse23);
extern Vector *Vee_SE23(const Matrix *matse23, Vector *out);
extern Vector *Log_Vee_SE23(const Matrix *matSE23, Vector *vectR9);
extern Vector *Adj_SE23(Matrix *mat, const Vector *vectR9, Vector *Adj);
extern Matrix *adj_SE23(const Matrix *mat, Matrix *adj);
extern Matrix *BoxPlus_SE23(const Matrix *mat, const Vector *vectR9, Matrix *out);
extern Matrix *OPlus_SE23(const Matrix *mat, const Vector *vectR9, Matrix *out);
extern Vector *BoxMinus_SE23(const Matrix *mat1, const Matrix *mat2, Vector *out);
extern Vector *OMinus_SE23(const Matrix *mat1, const Matrix *mat2, Vector *out);
extern Matrix *Jl_SE23(const Vector *vectR9, Matrix *jacobian);
extern Matrix *Jr_SE23(const Vector *vectR9, Matrix *jacobian);
extern int save_SE23_snapshot(const char *filename, const Matrix *matSE23);


#endif