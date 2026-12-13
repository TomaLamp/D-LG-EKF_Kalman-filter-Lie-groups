#include "EKF.h"
#include <math.h>

void EKF_init(EKF *kf){
  Identity(5, &kf->X);
  Identity(9, &kf->P);
  Identity(9, &kf->Q);

  INDEX(&kf->Q, 0, 0) = SIGMA_GYRO; INDEX(&kf->Q, 1, 1) = SIGMA_GYRO; INDEX(&kf->Q, 2, 2) = SIGMA_GYRO;
  INDEX(&kf->Q, 3, 3) = SIGMA_ACCEL; INDEX(&kf->Q, 4, 4) = SIGMA_ACCEL; INDEX(&kf->Q, 5, 5) = SIGMA_ACCEL;
  INDEX(&kf->Q, 6, 6) = SIGMA_POS; INDEX(&kf->Q, 7, 7) = SIGMA_POS; INDEX(&kf->Q, 8, 8) = SIGMA_POS;
}

Vector *f(Matrix *X, Vector *u[], Vector *out, double dt){
  INIT_VECT(velocity, 3);
  INIT_VECT(pos, 3);
  INIT_VECT(rot, 3);
  INIT_VECT(vectR3, 3);
  INIT_VECT(accel_globale, 3);
  INIT_MAT(R, 3, 3);
  Vector *tab[3];


  /*******************************************
  Calcul de la variation de la vitesse :
  Δv = (R * a_body - g_world) * dt
  ********************************************/
  subMatrix(X, 0, 3, 0, 3, &R);
  ProductMatrixVector(&R, u[1], 'r', &accel_globale);
  accel_globale.data[2] -= 9.81;
  ProductVect(&accel_globale, dt, &velocity);


  /*******************************************
  Calcul de la variation de la position :
  Δp = (v_body) * dt
  ********************************************/
  vectR3.data[0] = INDEX(X, 0, 3);
  vectR3.data[1] = INDEX(X, 1, 3);
  vectR3.data[2] = INDEX(X, 2, 3);
  ProductVect(&vectR3, dt, &pos);


  /*******************************************
  Calcul de la variation de la rotation :
  Δθ = ω * dt * π/180
  ********************************************/
  ProductVect(u[0], dt*M_PI/180, &rot);
  
  tab[0] = &rot;
  tab[1] = &velocity;
  tab[2] = &pos;
  BlockVect(tab, 3, out);
  return out;
}

void EKF_predict(EKF *kf, Vector *vectGyro, Vector *vectAcc, double dt) {
  INIT_MAT(T1, 5, 5);
  INIT_MAT(P1, 9, 9);
  INIT_MAT(Fmat, 9, 9);
  INIT_MAT(Jr, 9, 9);
  INIT_MAT(voidMat, 5, 5);
  INIT_MAT(voidMat9, 9, 9);
  INIT_MAT(voidMat92, 9, 9);
  INIT_MAT(voidMat93, 9, 9);
  INIT_MAT(voidMat94, 9, 9);
  INIT_VECT(Omega, 9);
  INIT_VECT(negOmega, 9);
  Vector *mesure[2];
  Matrix *tab1[3];
  Matrix *tab2[3];

  /*******************************************
  Propagation de l'état :
  X̂ = X̂ ⊕ f(X̂, u)
  ********************************************/
  mesure[0] = vectGyro;
  mesure[1] = vectAcc;
  f(&kf->X, mesure, &Omega, dt); // Ω = f(X̂, u)

  BoxPlus_SE23(&kf->X, &Omega, &T1); // X̂ = X̂ ⊕ Ω
  copyMatrix(&T1, &kf->X);


  /*******************************************
  Propagation de la covariance:
  F = adj_mat(Exp_Hat(-Ω*dt))
  P = F * P * F^T + Jr * Q * Jr^T
  ********************************************/
  ProductVect(&Omega, -1.0, &negOmega);
  adj_SE23(Exp_Hat_SE23(&negOmega, &voidMat), &Fmat);
  Jr_SE23(&Omega, &Jr);
  tab1[0] = &Fmat; tab1[1] = &kf->P; tab1[2] = Transpose(&Fmat, &voidMat9); // F * P * F^T
  tab2[0] = &Jr; tab2[1] = &kf->Q; tab2[2] = Transpose(&Jr, &voidMat92); // Jr * Q * Jr^T

  SommeMatrix(ProductMatrixMultiple(tab1, 3, &voidMat93), ProductMatrixMultiple(tab2, 3, &voidMat94), &P1);
  copyMatrix(&P1, &kf->P);
}

void generic_update(EKF *kf, Matrix *H, Matrix *Rn, Vector *dz, int dim){
  INIT_MAT(T1, 5, 5);
  INIT_MAT(HT, 9, dim);
  INIT_MAT(PHT, 9, dim);
  INIT_MAT(HPHT, dim, dim);
  INIT_MAT(S, dim, dim);
  INIT_MAT(Sinv, dim, dim);
  INIT_MAT(K, 9, dim);
  INIT_VECT(epsilon, 9);
  INIT_MAT(eye9, 9, 9);
  INIT_MAT(KH, 9, 9);
  INIT_MAT(IKH, 9, 9);
  INIT_MAT(P1, 9, 9);
  INIT_MAT(voidMat, 9, 9);
  
  Identity(9, &eye9);

  /*********************************
  Gain de Kalman :
  K = P * H^T * (H * P * H^T + R)⁻¹
  **********************************/
  Transpose(H, &HT); // H^T 
  ProductMatrix(&kf->P, &HT, &PHT); // P * H^T  (9×m) 
  ProductMatrix(H, &PHT, &HPHT); // H * P * H^T  (m×m) 
  SommeMatrix(&HPHT, Rn, &S); // S = H*P*H^T + R  (m×m) 
  if(dim!=1) Inverse(&S, &Sinv); // S⁻¹  (m×m) 
  else{if(fabs(INDEX(&S, 0, 0)) < 1e-6) return; INDEX(&Sinv, 0, 0)=1/INDEX(&S, 0, 0);} //cas m=1
  ProductMatrix(&PHT, &Sinv, &K); // K = P * H^T * S⁻¹  (9×m) 


  /*******************************************
  Mise à jour de l'état et de la covariance :
  X̂ = X̂ ⊕ (K * δz)
  P = (I - K*H) * P
  ********************************************/
  ProductMatrixVector(&K, dz, 'r', &epsilon); // ξ = K * δz  (9×1 via vecteur)

  BoxPlus_SE23(&kf->X, &epsilon, &T1); // X̂ = X̂ ⊕ ξ  (right-plus)
  copyMatrix(&T1, &kf->X);

  ProductMatrix(&K, H, &KH); // K * H
  SommeMatrix(&eye9, Product(&KH, -1.0, &voidMat), &IKH); // I - K*H
  ProductMatrix(&IKH, &kf->P, &P1); // (I - K*H) * P
  copyMatrix(&P1, &kf->P);


  /*******************************************
  Forcer la symetrie de P :
  P = (P + P^T)/2
  ********************************************/
  for(int i = 0; i < 9; i++) {
      for(int j = i + 1; j < 9; j++) {
          double val = (INDEX(&kf->P, i, j) + INDEX(&kf->P, j, i)) * 0.5;
          INDEX(&kf->P, i, j) = val;
          INDEX(&kf->P, j, i) = val;
      }
  }
}


void EKF_update_acc(EKF *kf, Vector *z_acc){
  INIT_MAT(R, 3, 3);
  INIT_MAT(RT, 3, 3);
  INIT_MAT(R_noise, 3, 3);
  INIT_MAT(H, 3, 9);
  INIT_MAT(skew_g, 3, 3);
  INIT_MAT(Zero3, 3, 6);
  INIT_MAT(eye3, 3, 3);
  INIT_VECT(g_world, 3); g_world.data[2] = 9.81;
  INIT_VECT(h_x, 3);
  INIT_VECT(voidVect, 3);
  INIT_VECT(dz, 3);
  Matrix *tab[2];

  Zero(3, 6, &Zero3);
  Identity(3, &eye3); 
  
  /*********************************
  Modèle :
  h(X) = R^T * g
  **********************************/
  subMatrix(&kf->X, 0, 3, 0, 3, &R);
  Transpose(&R, &RT);
  ProductMatrixVector(&RT, &g_world, 'r', &h_x);

  /*********************************
  Matrice d'observation :
  H = [[h(X)]x, 0₃ₓ₃, 0₃ₓ₃]
  **********************************/
  cross(&h_x, &skew_g);
  tab[0] = &skew_g; tab[1] = &Zero3; 
  BlockMat(tab, 2, 'r', &H);

  /*********************************
  Matrice de bruit R :
  **********************************/
  Product(&eye3, SIGMA_MEAS_ACCEL, &R_noise);

  /*********************************
  Calcule de l'innovation :
  dz = z_mesuré - h(X)
  **********************************/
  SommeVect(z_acc, ProductVect(&h_x, -1, &voidVect), &dz);

  generic_update(kf, &H, &R_noise, &dz, 3);
}


void EKF_update_Mag(EKF *kf, Vector *z_mag, Vector *m_earth){
  INIT_MAT(R, 3, 3);
  INIT_MAT(RT, 3, 3);
  INIT_MAT(R_noise, 3, 3);
  INIT_MAT(H, 3, 9);
  INIT_MAT(skew_g, 3, 3);
  INIT_MAT(Zero3, 3, 6);
  INIT_MAT(eye3, 3, 3);
  INIT_VECT(h_x, 3);
  INIT_VECT(voidVect, 3);
  INIT_VECT(dz, 3);
  Matrix *tab[2];

  Zero(3, 6, &Zero3);
  Identity(3, &eye3); 
  
  /*********************************
  Modèle :
  h(X) = R * m
  **********************************/
  subMatrix(&kf->X, 0, 3, 0, 3, &R);
  Transpose(&R, &RT);
  ProductMatrixVector(&RT, m_earth, 'r', &h_x);

  /*********************************
  Matrice d'observation :
  H = [[h(X)]x, 0₃ₓ₃, 0₃ₓ₃]
  **********************************/
  cross(&h_x, &skew_g);
  tab[0] = &skew_g; tab[1] = &Zero3; 
  BlockMat(tab, 2, 'r', &H);

  /*********************************
  Matrice de bruit R :
  **********************************/
  Product(&eye3, SIGMA_MEAS_MAG, &R_noise);

  /*********************************
  Calcule de l'innovation :
  dz = z_mesuré - h(X)
  **********************************/
  SommeVect(z_mag, ProductVect(&h_x, -1, &voidVect), &dz);

  generic_update(kf, &H, &R_noise, &dz, 3);
}


void EKF_update_baro(EKF *kf, double z_baro){
  INIT_MAT(R_noise, 1, 1);
  INIT_MAT(H, 1, 9);
  INIT_VECT(dz, 1);


  /*********************************
  Matrice d'observation :
  H = [0₃, 0₃, [0, 0, 1]]
  **********************************/
  Zero(1, 9, &H);
  INDEX(&H, 0, 8) = 1;

  /*********************************
  Matrice de bruit R :
  **********************************/
  INDEX(&R_noise, 0, 0) = SIGMA_MEAS_BARO;

  /*********************************
  Calcule de l'innovation :
  dz = z_mesuré - z_estimé
  **********************************/
  dz.data[0] = z_baro - INDEX(&kf->X, 2, 4);

  generic_update(kf, &H, &R_noise, &dz, 1);
}


void EKF_update_GPS(EKF *kf, Vector *z_pos, Vector *z_vel){
  INIT_MAT(R_noise, 6, 6);
  INIT_MAT(H, 6, 9);
  INIT_MAT(Zero3, 3, 3);
  INIT_MAT(eye3, 3, 3);
  INIT_VECT(dz, 6);

  Zero(6, 9, &H);
  Zero(3, 3, &Zero3);
  Identity(3, &eye3);
  Identity(6, &R_noise); 
  
  /*********************************
  Matrice d'observation :
  H = [[0₃ₓ₃, 0₃ₓ₃, I₃]
       [0₃ₓ₃, I₃, 0₃ₓ₃]]
  **********************************/
  INDEX(&H, 3, 3) = 1.0; INDEX(&H, 4, 4) = 1.0; INDEX(&H, 5, 5) = 1.0;
  INDEX(&H, 0, 6) = 1.0; INDEX(&H, 1, 7) = 1.0; INDEX(&H, 2, 8) = 1.0;
  
  /*********************************
  Matrice de bruit R :
  **********************************/
  for(int i=0; i<3; i++) INDEX(&R_noise, i, i) *= R_GPS_POS;
  for(int i=3; i<6; i++) INDEX(&R_noise, i, i) *= R_GPS_VEL;

  /*********************************
  Calcule de l'innovation :
  dz = z_mesuré - z_estimé
  **********************************/
  dz.data[0] = z_pos->data[0] - INDEX(&kf->X, 0, 4); 
  dz.data[1] = z_pos->data[1] - INDEX(&kf->X, 1, 4); 
  dz.data[2] = z_pos->data[2] - INDEX(&kf->X, 2, 4); 
  dz.data[3] = z_vel->data[0] - INDEX(&kf->X, 0, 3); 
  dz.data[4] = z_vel->data[1] - INDEX(&kf->X, 1, 3); 
  dz.data[5] = z_vel->data[2] - INDEX(&kf->X, 2, 3); 

  generic_update(kf, &H, &R_noise, &dz, 6);
}