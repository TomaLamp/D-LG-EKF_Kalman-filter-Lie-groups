#ifndef EKF_H
#define EKF_H

#include "SE23.h"

#define SIGMA_GYRO 0.01
#define SIGMA_ACCEL 0.1
#define SIGMA_POS 0.001

#define SIGMA_MEAS_ACCEL 0.5
#define SIGMA_MEAS_MAG 0.05
#define SIGMA_MEAS_BARO 0.5

#define INIT_EKF(name) \
    INIT_MAT(X_EKF, 5, 5); \
    INIT_MAT(P_EKF, 9, 9); \
    INIT_MAT(Q_EKF, 9, 9); \
    EKF name = {X_EKF, P_EKF, Q_EKF}


typedef struct{
    Matrix X;
    Matrix P;
    Matrix Q;
}EKF;

extern void EKF_init(EKF *kf);
extern void EKF_predict(EKF *kf, Vector *vectGyro, Vector *vectAcc, double dt);
extern void EKF_update_acc(EKF *kf, Vector *z_acc);
extern void EKF_update_Mag(EKF *kf, Vector *z_mag, Vector *m_earth);
extern void EKF_update_baro(EKF *kf, double z_baro);

#endif