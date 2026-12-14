#include <iostream>
#include <cstdlib>
#include "matrice.hpp"
#include "SO3.hpp"

using namespace std;


Matrix cross(Vector const& vectR3){
    Matrix matso3({{0, -vectR3[2], vectR3[1]},
                   {vectR3[2], 0, -vectR3[0]},
                   {-vectR3[1], vectR3[0], 0}});

    return matso3;
}


bool SO3::is_group(Matrix const& mat){
    bool isgroup = false;
   
    if(mat.shape() == tuple<int, int>(3,3) && mat.det() - 1 < pow(10, -10) && (mat * mat.T()).near(Matrix::Identity(3))){
        isgroup = true;
    }

    return isgroup;
}


bool SO3::is_tangent(Matrix const& mat){
    bool istangent = false;
    double test = 1;
    if(mat.shape() == tuple<int, int>(3,3) && mat.T() == -1 * mat && mat[0][0] == 0 && mat[1][1] == 0 && mat[2][2] == 0){
        istangent = true;
    }

    return istangent;
}


Matrix SO3::hat(Vector const& vectR3){
    return cross(vectR3);
}


Matrix SO3::Exp(Matrix const& matso3){
    double scalTeta = sqrt(pow(matso3[1][0], 2) + pow(matso3[0][2], 2) + pow(matso3[2][1], 2));
    double sinT;
    double cosT;

    if(scalTeta < 1e-6){
        double teta2 = scalTeta * scalTeta;
        sinT = 1.0 - teta2 / 6.0 + teta2 * teta2 / 120.0;
        cosT = 0.5 - teta2 / 24.0 + teta2 * teta2 / 720.0;
    }else{
        sinT = sin(scalTeta) / scalTeta;
        cosT = (1.0 - cos(scalTeta)) / pow(scalTeta, 2);
    }

    Matrix matSO3 = Matrix::Identity(3) + sinT * matso3 + cosT * matso3 * matso3;

    return matSO3;
}


Matrix SO3::Exp_hat(Vector const& vectR3){
    return Exp(hat(vectR3));
}


Vector SO3::vee(Matrix const& matso3){
    Vector vectR3({matso3[2][1], matso3[0][2], matso3[1][0]});
    return vectR3;
}


Matrix SO3::Log(Matrix const& matSO3){
    double scalTeta = acos((matSO3.Trace()- 1)/2);

    double coef;
    if(scalTeta < 1e-6){
        double teta2 = scalTeta * scalTeta;
        coef = 0.5 + teta2 / 12.0 + 7.0 * teta2 * teta2 / 720.0;
    }else{
        coef = scalTeta / (2.0 * sin(scalTeta));
    }

    Matrix matso3 = coef * (matSO3 - matSO3.T());
    return matso3;
}


Vector SO3::Log_vee(Matrix const& matSO3){
    return vee(Log(matSO3));
}


Vector SO3::Adj(Matrix const& matSO3, Vector const& vectR3){
    return matSO3 * vectR3;
}


Matrix SO3::Boxplus(Matrix const& matSO3, Vector const& vectR3){
    return matSO3 * Exp_hat(vectR3);

}


Matrix SO3::oplus(Matrix const& matSO3, Vector const& vectR3){
    return Exp_hat(vectR3) * matSO3;
}


Vector SO3::Boxminus(Matrix const& mat1SO3, Matrix const& mat2SO3){
    return Log_vee(mat2SO3.T() * mat1SO3);
}


Vector SO3::ominus(Matrix const& mat1SO3, Matrix const& mat2SO3){
    return Log_vee(mat1SO3 * mat2SO3.T());
}


Matrix SO3::Jl(Vector const& vectR3){
    double scalTeta = vectR3.Norm();
    double teta2 = scalTeta * scalTeta;
    double cosT;
    double sinT;

    if(scalTeta < 1e-6){
        cosT = 0.5 - teta2 / 24.0 + teta2 * teta2 / 720.0;
        sinT = 1.0 / 6.0 - teta2 / 120.0 + teta2 * teta2 / 5040.0;
    }else{
        cosT = (1.0 - cos(scalTeta)) / teta2;
        sinT = (scalTeta - sin(scalTeta)) / (teta2 * scalTeta);
    }

    Matrix matso3 = cross(vectR3);
    return Matrix::Identity(3) + cosT * matso3 + sinT * matso3 * matso3;
}


Matrix SO3::Jr(Vector const& vectR3){
    return Jl(-1*vectR3);
}

Vector SO3::sampleNoiseAxis(unsigned int seed){
    std::srand(seed);
    Vector axis({
        static_cast<double>(std::rand() % 100) / 100.0,
        static_cast<double>(std::rand() % 100) / 100.0,
        static_cast<double>(std::rand() % 100) / 100.0
    });
    return axis;
}
