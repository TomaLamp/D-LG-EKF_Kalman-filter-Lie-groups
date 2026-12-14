#include "SO3.h"


Matrix *cross(Vector *vectR3, Matrix *matso3){
    createMatrix((double[]){0, -vectR3->data[2], vectR3->data[1],
                            vectR3->data[2], 0, -vectR3->data[0],
                            -vectR3->data[1], vectR3->data[0], 0}, 3, 3, matso3);
    
    return matso3;
}


bool is_SO3(Matrix *mat){
    bool isgroup = false;
    INIT_MAT(voidMat1, 3, 3);
    INIT_MAT(voidMat2, 3, 3);
    INIT_MAT(eye, 3, 3);

    Identity(3, &eye);

    if(det(mat) - 1 < pow(10, -7) && isNear(&eye, ProductMatrix(mat, Transpose(mat, &voidMat1), &voidMat2))){
        isgroup = true;
    }

    return isgroup;
}


bool is_so3(Matrix *mat){
    bool istangent = false;
    INIT_MAT(voidMat1, 3, 3);
    INIT_MAT(voidMat2, 3, 3);

    if(isNear(Transpose(mat, &voidMat1), Product(mat, -1, &voidMat2)) && INDEX(mat, 0, 0) == 0 && INDEX(mat, 1, 1) == 0 && INDEX(mat, 2, 2) == 0){
        istangent = true;
    }

    return istangent;
}


Matrix *Hat_SO3(Vector *vectR3, Matrix *matso3){
    return cross(vectR3, matso3);
}


Matrix *Exp_SO3(Matrix *matso3, Matrix *matSO3){
    double teta = sqrt(INDEX(matso3,1,0)*INDEX(matso3,1,0) + INDEX(matso3,0,2)*INDEX(matso3,0,2) + INDEX(matso3,2,1)*INDEX(matso3,2,1));
    double sinT;
    double cosT;

    INIT_MAT(voidMat1, 3, 3);
    INIT_MAT(eye3, 3, 3);
    INIT_MAT(productSin, 3, 3);
    INIT_MAT(productCos, 3, 3);

    if(teta < 1e-6){
        sinT = 1.0-teta*teta/6.0;
        cosT = 0.5-teta*teta/24.0;
    }else{
        sinT = sin(teta)/teta;
        cosT = (1-cos(teta))/(teta*teta);
    }
    Identity(3, &eye3);
    Product(matso3, sinT, &productSin);
    Product(ProductMatrix(matso3,matso3,&voidMat1), cosT, &productCos);
    SommeMatrix(&productCos, SommeMatrix(&eye3 , &productSin, &voidMat1), matSO3);

    return matSO3;
}


Matrix *Exp_Hat_SO3(Vector *vectR3, Matrix *matSO3){
    INIT_MAT(voidMat, 3, 3);

    Exp_SO3(Hat_SO3(vectR3, &voidMat), matSO3);

    return matSO3;
}


Vector *vee_SO3(Matrix *matso3, Vector *vectR3){

    vectR3->taille = 3;

    vectR3->data[0] = -INDEX(matso3,1,2);
    vectR3->data[1] = INDEX(matso3,0,2);
    vectR3->data[2] = -INDEX(matso3,0,1);
    return vectR3;
}


Matrix *Log_SO3(Matrix *matSO3, Matrix *matso3){
    double scalTeta = acos((Trace(matSO3)-1)/2);
    INIT_MAT(voidMat, 3, 3);
    INIT_MAT(voidMat2, 3, 3);
    INIT_MAT(RminusTR, 3, 3);

    double coef;
    if(scalTeta < 1e-6){
        coef = 0.5 + scalTeta*scalTeta/12.0;
    }else{
        coef = scalTeta/(2*sin(scalTeta));
    }

    SommeMatrix(matSO3, Product(Transpose(matSO3, &voidMat),-1, &voidMat2), &RminusTR);
    Product(&RminusTR, coef, matso3);

    return matso3;
}


Vector *Log_vee_SO3(Matrix *matSO3, Vector *vectR3){
    INIT_MAT(voidMat, 3, 3);

    vee_SO3(Log_SO3(matSO3, &voidMat), vectR3);

    return vectR3;
}


Vector *Adj_SO3(Matrix *matSO3, Vector *scalTeta, Vector *out){
    return ProductMatrixVector(matSO3, scalTeta, 'r', out);
}


Matrix *BoxPlus_SO3(Matrix *mat1, Vector *vectR3, Matrix *out){
    INIT_MAT(voidMat, 3, 3);

    ProductMatrix(mat1, Exp_Hat_SO3(vectR3, &voidMat), out);

    return out;
}


Matrix *OPlus_SO3(Matrix *mat1, Vector *vectR3, Matrix *out){
    INIT_MAT(voidMat, 3, 3);

    ProductMatrix(Exp_Hat_SO3(vectR3, &voidMat), mat1, out);

    return out;
}


Vector *BoxMinus_SO3(Matrix *mat1, Matrix *mat2, Vector *out){
    INIT_MAT(voidMat, 3, 3);
    INIT_MAT(voidMat2, 3, 3);

    Log_vee_SO3(ProductMatrix(Transpose(mat2, &voidMat), mat1, &voidMat2), out);

    return out;
}


Vector *OMinus_SO3(Matrix *mat1, Matrix *mat2, Vector *out){
    INIT_MAT(voidMat, 3, 3);
    INIT_MAT(voidMat2, 3, 3);

    Log_vee_SO3(ProductMatrix(mat1, Transpose(mat2, &voidMat), &voidMat2), out);

    return out;
}


Matrix *Jl_SO3(Vector *vectR3, Matrix *Jacobian){
    double scalTeta = Norm(vectR3);
    INIT_MAT(voidMat, 3, 3);
    INIT_MAT(matso3, 3, 3);
    INIT_MAT(productSin, 3, 3);
    INIT_MAT(productCos, 3, 3);
    INIT_MAT(eye, 3, 3);

    double sinT;
    double cosT;
    if(scalTeta < 1e-6){
        sinT = 1.0/6.0 - scalTeta*scalTeta/120.0;
        cosT =  0.5-scalTeta*scalTeta/24.0;
    }else{
        sinT = (scalTeta - sin(scalTeta))/pow(scalTeta, 3);
        cosT = (1 - cos(scalTeta))/pow(scalTeta, 2);
    }

    Identity(3, &eye);
    cross(vectR3, &matso3);
    Product(&matso3, cosT, &productCos);
    Product(ProductMatrix(&matso3, &matso3, &voidMat), sinT, &productSin);

    SommeMatrix(&productSin, SommeMatrix(&eye , &productCos, &voidMat), Jacobian);

    return Jacobian;

}


Matrix *Jr_SO3(Vector *vectR3, Matrix *jacobian){

    Vector MinusVect = CREATE_VECT(((double[]){-vectR3->data[0], -vectR3->data[1], -vectR3->data[2]}), 3);
    Jl_SO3(&MinusVect, jacobian);

    return jacobian;
}


int export_SO3_diagnostic(const char *outputTag){
    char command[256];
    if(outputTag == NULL){
        return -1;
    }
    sprintf(command, "echo SO3_DIAG_%s", outputTag);
    return system(command);
}
