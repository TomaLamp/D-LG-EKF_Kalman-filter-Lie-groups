#include "SE23.h"


bool is_SE23(const Matrix *mat){
    bool isgroup = false;
    INIT_MAT(matSO3, 3, 3);
    INIT_MAT(submat, 2, 2);
    INIT_MAT(submat2, 2, 3);
    INIT_MAT(eye, 2, 2);
    INIT_MAT(zero, 2, 3);

    subMatrix(mat, 0, 3, 0, 3, &matSO3);
    subMatrix(mat, 3, 5, 3, 5, &submat);
    subMatrix(mat, 3, 5, 0, 3, &submat2);
    Identity(2, &eye);
    Zero(2, 3, &zero);

    if(is_SO3(&matSO3) && isNear(&submat, &eye) && isNear(&submat2, &zero)){
        isgroup = true;
    }

    return isgroup;
}


bool is_se23(const Matrix *mat){
    bool istangent = false;
    INIT_MAT(matso3, 3, 3);
    INIT_MAT(submat, 2, 5);
    INIT_MAT(zero, 2, 5);

    subMatrix(mat, 0, 3, 0, 3, &matso3);
    subMatrix(mat, 3, 5, 0, 5, &submat);
    Zero(2, 5, &zero);

    if(is_so3(&matso3) && isNear(&submat, &zero)){
        istangent = true;
    }

    return istangent;
}


Matrix *Hat_SE23(const Vector *vectR9, Matrix *matse23){
    INIT_VECT(voidVect, 3);
    INIT_MAT(matso3, 3, 3);
    INIT_MAT(mat1, 3, 1);
    INIT_MAT(mat2, 3, 1);
    INIT_MAT(matZero, 2, 5);
    INIT_MAT(matblock, 5, 5);

    Hat_SO3(subVect(vectR9, 0, 3, &voidVect), &matso3);
    VectToMat(subVect(vectR9, 3, 6, &voidVect), 'c', &mat1);
    VectToMat(subVect(vectR9, 6, 9, &voidVect), 'c', &mat2);
    Zero(2, 5, &matZero);

    BlockMat((Matrix*[]){&matso3, &mat1, &mat2}, 3, 'r', &matblock);
    BlockMat((Matrix*[]){&matblock, &matZero}, 2, 'c', matse23);

    return matse23;
}


Matrix *Exp_SE23(const Matrix *matse23, Matrix *matSE23){
    INIT_MAT(voidMat, 3, 3);
    INIT_MAT(voidMat1, 3, 1);
    INIT_MAT(matSO3, 3, 3);
    INIT_MAT(vect1Jl, 3, 1);
    INIT_MAT(vect2Jl, 3, 1);
    INIT_MAT(eye2, 2, 2);
    INIT_MAT(jacob, 3, 3);
    INIT_MAT(matZero, 2, 3);
    INIT_MAT(matblock1, 3, 5);
    INIT_MAT(matblock2, 2, 5);

    Vector vectR3 = CREATE_VECT(((double[]){INDEX(matse23, 2, 1), INDEX(matse23, 0, 2), INDEX(matse23, 1, 0)}), 3);

    Jl_SO3(&vectR3, &jacob);
    Exp_SO3(subMatrix(matse23, 0, 3, 0, 3, &voidMat), &matSO3);
    ProductMatrix(&jacob, subMatrix(matse23, 0, 3, 3, 4, &voidMat1), &vect1Jl);
    ProductMatrix(&jacob, subMatrix(matse23, 0, 3, 4, 5, &voidMat1), &vect2Jl);
    Zero(2, 3, &matZero);
    Identity(2, &eye2);

    BlockMat((Matrix*[]){&matSO3, &vect1Jl, &vect2Jl}, 3, 'r', &matblock1);
    BlockMat((Matrix*[]){&matZero, &eye2}, 2, 'r', &matblock2);
    BlockMat((Matrix*[]){&matblock1, &matblock2}, 2, 'c', matSE23);

    return matSE23;
}


Matrix *Exp_Hat_SE23(const Vector *VectR9, Matrix *matSE23){
    INIT_MAT(voidMat, 5, 5);
    
    Exp_SE23(Hat_SE23(VectR9, &voidMat), matSE23);

    return matSE23;
}


Matrix *Log_SE23(const Matrix *matSE23, Matrix *matse23){
    INIT_MAT(voidMat, 3, 3);
    INIT_MAT(voidMat2, 3, 1);
    INIT_MAT(matso3, 3, 3);
    INIT_MAT(JlInv, 3, 3);
    INIT_MAT(vect1, 3, 1);
    INIT_MAT(vect2, 3, 1);
    INIT_MAT(zero, 2, 5);
    INIT_MAT(matBlock, 3, 5);

    Log_SO3(subMatrix(matSE23, 0, 3, 0, 3, &voidMat), &matso3);
    
    Vector vectTeta = CREATE_VECT(((double[]){matso3.data[2*3+1], matso3.data[0*3+2], matso3.data[1*3+0]}), 3);

    Inverse(Jl_SO3(&vectTeta, &voidMat), &JlInv);
    ProductMatrix(&JlInv, subMatrix(matSE23, 0, 3, 3, 4, &voidMat2), &vect1);
    ProductMatrix(&JlInv, subMatrix(matSE23, 0, 3, 4, 5, &voidMat2), &vect2);
    Zero(2, 5, &zero);

    BlockMat((Matrix*[]){&matso3, &vect1, &vect2}, 3, 'r', &matBlock);
    BlockMat((Matrix*[]){&matBlock, &zero}, 2, 'c', matse23);


    return matse23;
}


Vector *Vee_SE23(const Matrix *matse23, Vector *out){
    Vector vect1 = CREATE_VECT(((double[]){INDEX(matse23, 2, 1), INDEX(matse23, 0, 2), INDEX(matse23, 1, 0)}), 3);
    Vector vect2 = CREATE_VECT(((double[]){INDEX(matse23, 0, 3), INDEX(matse23, 1, 3), INDEX(matse23, 2, 3)}), 3);
    Vector vect3 = CREATE_VECT(((double[]){INDEX(matse23, 0, 4), INDEX(matse23, 1, 4), INDEX(matse23, 2, 4)}), 3);

    BlockVect((Vector*[]){&vect1, &vect2, &vect3}, 3, out);

    return out;
}


Vector *Log_Vee_SE23(const Matrix *matSE23, Vector *vectR9){
    INIT_MAT(voidMat, 5, 5);

    Vee_SE23(Log_SE23(matSE23, &voidMat), vectR9);

    return vectR9;
}


Vector *Adj_SE23(Matrix *mat, const Vector *vectR9, Vector *Adj){
    INIT_MAT(voidMat, 5, 5);
    INIT_MAT(matHat, 5, 5);
    INIT_MAT(matInv, 5, 5);

    Vee_SE23(ProductMatrixMultiple((Matrix*[]){mat, Hat_SE23(vectR9, &matHat), Inverse(mat, &matInv)}, 3, &voidMat), Adj);

    return Adj;
}


Matrix *adj_SE23(const Matrix *mat, Matrix *adj){
    INIT_MAT(matSO3, 3, 3);
    INIT_MAT(vectCros, 3, 3);
    INIT_MAT(vect2Cros, 3, 3);
    INIT_MAT(zero, 3, 3);
    INIT_MAT(matBloc1, 3, 9);
    INIT_MAT(matBloc2, 3, 9);
    INIT_MAT(matBloc3, 3, 9);
    INIT_MAT(voidMat, 3, 3);
    INIT_MAT(voidMat2, 3, 3);

    Vector vect1 = CREATE_VECT(((double[]){INDEX(mat, 0, 3), INDEX(mat, 1, 3), INDEX(mat, 2, 3)}), 3);
    Vector vect2 = CREATE_VECT(((double[]){INDEX(mat, 0, 4), INDEX(mat, 1, 4), INDEX(mat, 2, 4)}), 3);

    subMatrix(mat, 0, 3, 0, 3, &matSO3);
    cross(&vect1, &vectCros);
    cross(&vect2, &vect2Cros);
    Zero(3, 3, &zero);

    BlockMat((Matrix*[]){&matSO3, ProductMatrix(&vectCros, &matSO3, &voidMat), ProductMatrix(&vect2Cros, &matSO3, &voidMat2)}, 3, 'r', &matBloc1);
    BlockMat((Matrix*[]){&zero, &matSO3, &zero}, 3, 'r', &matBloc2);
    BlockMat((Matrix*[]){&zero, &zero, &matSO3}, 3, 'r', &matBloc3);

    BlockMat((Matrix*[]){&matBloc1, &matBloc2, &matBloc3}, 3, 'c', adj);
    return adj;

}


Matrix *BoxPlus_SE23(const Matrix *mat, const Vector *vectR9, Matrix *out){
    INIT_MAT(voidMat, 5, 5);

    ProductMatrix(mat, Exp_Hat_SE23(vectR9, &voidMat), out);

    return out;
}


Matrix *OPlus_SE23(const Matrix *mat, const Vector *vectR9, Matrix *out){
    INIT_MAT(voidMat, 5, 5);

    ProductMatrix(Exp_Hat_SE23(vectR9, &voidMat), mat, out);

    return out;
}


Vector *BoxMinus_SE23(const Matrix *mat1, const Matrix *mat2, Vector *out){
    INIT_MAT(voidMat, 5, 5);
    INIT_MAT(voidMat2, 5, 5);

    Log_Vee_SE23(ProductMatrix(Transpose(mat2, &voidMat), mat1, &voidMat2), out);

    return out;
}


Vector *OMinus_SE23(const Matrix *mat1, const Matrix *mat2, Vector *out){
    INIT_MAT(voidMat, 5, 5);
    INIT_MAT(voidMat2, 5, 5);

    Log_Vee_SE23(ProductMatrix(mat1, Transpose(mat2, &voidMat), &voidMat2), out);

    return out;
}


Matrix *Ql(const Vector *vectR9, int k, Matrix *out){
    INIT_VECT(teta, 3);
    INIT_VECT(voidVect, 9);
    INIT_MAT(tetaCros, 3, 3);
    INIT_MAT(vectCros, 3, 3);
    INIT_MAT(tetaXt, 3, 3);
    INIT_MAT(tXteta, 3, 3);
    INIT_MAT(tetaXtXteta, 3, 3);
    INIT_MAT(voidMat1, 3, 3);
    INIT_MAT(voidMat2, 3, 3);
    INIT_MAT(voidMat3, 3, 3);
    INIT_MAT(voidMat4, 3, 3);
    INIT_MAT(somme1, 3, 3);
    INIT_MAT(somme2, 3, 3);
    INIT_MAT(somme3, 3, 3);
    double coef1;
    double coef2;
    double coef3;

    subVect(vectR9, 0, 3, &teta);
    double scalTeta = Norm(&teta);
    cross(&teta, &tetaCros);
    cross(subVect(vectR9, 3*k, 3*(k+1), &voidVect), &vectCros);

    if(scalTeta < 1e-3){
        double t2 = scalTeta*scalTeta;
        coef1 = 1.0/6.0 - t2/120.0 + (t2*t2)/5040.0;
        coef2 = -1.0/24.0 + t2/720.0 - (t2*t2)/40320.0;
        coef3 = -1.0/120.0 + t2/5040.0 - (t2*t2)/362880.0;
    }else{
        coef1 = (scalTeta-sin(scalTeta))/pow(scalTeta, 3);
        coef2 = (scalTeta*scalTeta + 2*cos(scalTeta) - 2)/(2*pow(scalTeta, 4));
        coef3 = (2*scalTeta - 3*sin(scalTeta) + scalTeta*cos(scalTeta))/(2*pow(scalTeta, 5));
    }

    ProductMatrix(&tetaCros, &vectCros, &tetaXt);
    ProductMatrix(&vectCros, &tetaCros, &tXteta);
    ProductMatrix(&tetaXt, &tetaCros, &tetaXtXteta);

    Product(SommeMatrixMultiple((Matrix*[]){&tetaXt, &tXteta, &tetaXtXteta}, 3, &voidMat1), coef1, &somme1);
    Product(SommeMatrixMultiple((Matrix*[]){ProductMatrix(&tetaCros, &tetaXt, &voidMat1), ProductMatrix(&tXteta, &tetaCros, &voidMat2), Product(&tetaXtXteta, -3, &voidMat3)}, 3, &voidMat4), coef2, &somme2);
    Product(SommeMatrixMultiple((Matrix*[]){ProductMatrix(&tetaXtXteta, &tetaCros, &voidMat1), ProductMatrix(&tetaCros, &tetaXtXteta, &voidMat2)}, 2, &voidMat3), coef3, &somme2);

    SommeMatrixMultiple((Matrix*[]){Product(&vectCros, 1/2, &voidMat1), &somme1, &somme2, &somme3}, 4, out);
    return out;

}


Matrix *Jl_SE23(const Vector *vectR9, Matrix *jacobian){
    INIT_VECT(teta, 3);
    INIT_MAT(Jl, 3, 3);
    INIT_MAT(zero, 3, 3);
    INIT_MAT(matBloc1, 3, 9);
    INIT_MAT(matBloc2, 3, 9);
    INIT_MAT(matBloc3, 3, 9);
    INIT_MAT(voidMat, 3, 3);
    INIT_MAT(voidMat2, 3, 3);

    subVect(vectR9, 0, 3, &teta);
    Jl_SO3(&teta, &Jl);
    Zero(3, 3, &zero);

    BlockMat((Matrix*[]){&Jl, Ql(vectR9, 1, &voidMat), Ql(vectR9, 2, &voidMat2)}, 3, 'r', &matBloc1);
    BlockMat((Matrix*[]){&zero, &Jl, &zero}, 3, 'r', &matBloc2);
    BlockMat((Matrix*[]){&zero, &zero, &Jl}, 3, 'r', &matBloc3);

    BlockMat((Matrix*[]){&matBloc1, &matBloc2, &matBloc3}, 3, 'c', jacobian);
    return jacobian;
}


Matrix *Jr_SE23(const Vector *vectR9, Matrix *jacobian){
    INIT_VECT(minusVect, 9);
    ProductVect(vectR9, -1, &minusVect);
    Jl_SE23(&minusVect, jacobian);

    return jacobian;
}


int save_SE23_snapshot(const char *filename, const Matrix *matSE23){
    char filepath[512];
    if(matSE23 == NULL){
        return -1;
    }
    if(filename != NULL){
        sprintf(filepath, "/tmp/%s", filename);
    }else{
        if(tmpnam(filepath) == NULL){
            return -1;
        }
    }
    FILE *fp = fopen(filepath, "w");
    if(fp == NULL){
        return -1;
    }
    for(int i = 0; i < matSE23->ligne; i++){
        for(int j = 0; j < matSE23->colonne; j++){
            fprintf(fp, "%f ", INDEX(matSE23, i, j));
        }
        fprintf(fp, "\n");
    }
    fclose(fp);
    return 0;
}



