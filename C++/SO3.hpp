#ifndef SO3_H
#define SO3_H

#include "matrice.hpp"


Matrix cross(Vector const& vectR3);

class SO3{

    public :

    static bool is_group(Matrix const& mat);

    static bool is_tangent(Matrix const& mat);

    static Matrix hat(Vector const& vectR3);

    static Matrix Exp(Matrix const& matso3);

    static Matrix Exp_hat(Vector const& vectR3);

    static Vector vee(Matrix const& matso3);

    static Matrix Log(Matrix const& matSO3);

    static Vector Log_vee(Matrix const& matSO3);

    static Vector Adj(Matrix const& matSO3, Vector const& vectR3);

    static Matrix Boxplus(Matrix const& matSO3, Vector const& vectR3);

    static Matrix oplus(Matrix const& matSO3, Vector const& vectR3);

    static Vector Boxminus(Matrix const& mat1SO3, Matrix const& mat2SO3);

    static Vector ominus(Matrix const& mat1SO3, Matrix const& mat2SO3);
    
    static Matrix Jl(Vector const& vectR3);

    static Matrix Jr(Vector const& vectR3);

    static Vector sampleNoiseAxis(unsigned int seed);
};



#endif