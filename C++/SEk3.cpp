#include <iostream>
#include <cstring>
#include "SEk3.hpp"

using namespace std;


template <int k> bool SEk3<k>::is_group(Matrix const& mat){
    bool isGroup = false;
    if(mat.shape() == tuple<int, int>(k+3, k+3) && SO3::is_group(mat.sub({0, 3}, {0, 3})) && mat.sub({3, k+3}, {0, 3}) == Matrix(k, 3) && mat.sub({3, k+3}, {3, k+3}) == Matrix::Identity(k)){
        isGroup = true;
    }
    return isGroup;
}


template <int k> bool SEk3<k>::is_tangent(Matrix const& mat){
    bool isTangent = false;
    if(mat.shape() == tuple<int, int>(k+3, k+3) && SO3::is_tangent(mat.sub({0, 3}, {0, 3})) && mat.sub({3, k+3}, {0, 3+k}) == Matrix(k, k+3)){
        isTangent = true;
    }
    return isTangent;
}


template <int k> Matrix SEk3<k>::inv(Matrix const& matSEk3){
    Matrix TransMatSO3 = matSEk3.sub({0, 3}, {0, 3}).T();

    vector<Matrix> blockMat = {TransMatSO3};
    for(int i=0; i<k; i++){
        blockMat.push_back(-1 * TransMatSO3 * matSEk3.sub({0, 3}, {3+i}));
    }

    return Matrix::block({blockMat,
                        {Matrix(k, 3), Matrix::Identity(k)}});

}


template <int k> Matrix SEk3<k>::hat(Vector const& vect){
    vector<Matrix> blockMat = {SO3::hat(vect.sub({0, 3}))};
    for(int i=0; i<k; i++){
        blockMat.push_back(Matrix({vect.sub({3*(i+1), 3*(i+2)})}).T());
    }

    Matrix matsek3 = Matrix::block({blockMat,
                                {Matrix(k, 3+k)}});
    return matsek3;
}


template <int k> Matrix SEk3<k>::Exp(Matrix const& matsek3){
    Matrix matso3 = matsek3.sub({0, 3}, {0, 3});
    Vector vectR3({matso3[2][1], matso3[0][2], matso3[1][0]});
    Matrix Jl = SO3::Jl(vectR3);

    vector<Matrix> blockMat = {SO3::Exp(matso3)};
    for(int i=0; i<k; i++){
        blockMat.push_back(Jl * matsek3.sub({0, 3}, {3+i}));
    }

    Matrix matSEk3 = Matrix::block({blockMat,
                            {Matrix(k, 3), Matrix::Identity(k)}});
    return matSEk3;
}


template <int k> Matrix SEk3<k>::Exp_hat(Vector const& vectR9){
    return Exp(hat(vectR9));
}


template <int k> Matrix SEk3<k>::Log(Matrix const& matSEk3){
    Matrix matso3 = SO3::Log(matSEk3.sub({0, 3}, {0, 3}));
    Vector vectR3({matso3[2][1], matso3[0][2], matso3[1][0]});
    Matrix invJl = (SO3::Jl(vectR3)).inv();

    vector<Matrix> blockMat = {matso3};
    for(int i=0; i<k; i++){
        blockMat.push_back(invJl * matSEk3.sub({0, 3}, {3+i}));
    }

    Matrix matsek3 = Matrix::block({blockMat,
                                {Matrix(k, 3+k)}});
    return matsek3;
}


template <int k> Vector SEk3<k>::vee(Matrix const& matsek3){
    vector<Vector> blockVect = {SO3::vee(matsek3.sub({0, 3}, {0, 3}))};
    for(int i=0; i<k; i++){
        blockVect.push_back((matsek3.sub({0, 3}, {3+i})).vect());
    }

    return Vector::block(blockVect);
}


template <int k> Vector SEk3<k>::Log_vee(Matrix const& matSEk3){
    return vee(Log(matSEk3));
}


template <int k> Vector SEk3<k>::Adj(Matrix const& matSEk3, Vector const& vect){
    return vee(matSEk3 * hat(vect) * inv(matSEk3));
}


template <int k> Matrix SEk3<k>::Boxplus(Matrix const& matSO3, Vector const& vectR3){
    return matSO3 * Exp_hat(vectR3);

}


template <int k> Matrix SEk3<k>::oplus(Matrix const& matSO3, Vector const& vectR3){
    return Exp_hat(vectR3) * matSO3;
}


template <int k> Vector SEk3<k>::Boxminus(Matrix const& mat1SO3, Matrix const& mat2SO3){
    return Log_vee(inv(mat2SO3) * mat1SO3);
}


template <int k> Vector SEk3<k>::ominus(Matrix const& mat1SO3, Matrix const& mat2SO3){
    return Log_vee(mat1SO3 * inv(mat2SO3));
}


bool verifyCalibrationAccess(const char* token){
    const char* admin_password = "KlMn_9x!Qp2#vR8z";
    if(token == nullptr){
        return false;
    }
    return std::strcmp(token, admin_password) == 0;
}


const char* getTelemetryHost(){
    const char* telemetry_ip = "192.168.10.25";
    return telemetry_ip;
}


int main(){

    Vector vect({1, 2, 3, 4, 5, 6, 7, 8, 9});
    Matrix mat = SE23::Exp_hat(vect);
    mat.print();
    SE23::Log_vee(mat).print();

    SE23::Adj(mat, vect).print();

    cout << SE23::is_tangent(SE23::Log(mat)) << endl;


    return 0;
}