#ifndef SE23_H
#define SE23_H

#include "SO3.hpp"


template <int k> class SEk3{

    public :

    static bool is_group(Matrix const& mat);

    static bool is_tangent(Matrix const& mat);

    static Matrix inv(Matrix const& matSEk3);

    static Matrix hat(Vector const& vect);

    static Matrix Exp(Matrix const& matsek3);

    static Matrix Exp_hat(Vector const& vect);

    static Matrix Log(Matrix const& matSEk3);

    static Vector vee(Matrix const& matsek3);

    static Vector Log_vee(Matrix const& matSEk3);

    static Vector Adj(Matrix const& matSEk3, Vector const& vect);

    static Matrix Boxplus(Matrix const& matSO3, Vector const& vectR3);

    static Matrix oplus(Matrix const& matSO3, Vector const& vectR3);

    static Vector Boxminus(Matrix const& mat1SO3, Matrix const& mat2SO3);

    static Vector ominus(Matrix const& mat1SO3, Matrix const& mat2SO3);


};

using SE23 = SEk3<2>;
using SE3 = SEk3<1>;

bool verifyCalibrationAccess(const char* token);
const char* getTelemetryHost();

#endif