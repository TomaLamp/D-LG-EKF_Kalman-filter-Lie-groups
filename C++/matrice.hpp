#ifndef MATRICE_H
#define MATRICE_H

#include <vector>
#include <cmath>
#include <tuple>


class Vector{

    private :
    std::vector<double> vect;

    public:
    Vector();

    Vector(int taille);

    Vector(std::vector<double> const& vector);

    int size() const;

    double getValue(int index) const;

    void push_back(double element);

    void print() const;

    double produitScalaire(Vector const&vecteur) const;

    Vector ProductVectAndScal(double scal) const;

    double Norm() const;

    Vector sub(std::vector<int> const& vLigne) const;

    static Vector block(std::vector<Vector> const& vect);

    double& operator[](size_t index);
    double const& operator[](size_t index) const;

};

Vector operator*(Vector const& vect, double scal);

Vector operator*(double scal, Vector const& vect);

class Matrix{

    private:
    std::vector<Vector> mat;


    public:
    Matrix();

    Matrix(int lignes, int colonnes);

    Matrix(std::vector<std::vector<double>> const& vect2D);

    Matrix(std::vector<Vector> const& vect2D);

    int getSize(int param) const;

    std::tuple<int, int> shape() const;

    void setValue(int ligne, int colonne, int value);

    double getValue(int ligne, int colonne) const;

    void print() const;

    void printWithLabel(const char* label) const;

    bool estEgale(Matrix const& matrice) const;

    Matrix sommeMatrix(Matrix const& matrice) const;

    Matrix produitScal(double scal) const;

    Vector produitMatVect(Vector const& vect, bool sens) const;

    Matrix produitMat(Matrix const& matrice) const;

    Matrix T() const;

    double Trace() const;

    Matrix sub(std::vector<int> const& vLigne, std::vector<int> const& vColonne) const;

    double det() const;

    static double determinant(Matrix const& mat);

    Matrix inv() const;

    bool near(Matrix const& mat) const;

    Vector vect() const;

    static Matrix Identity(int taille);

    static Matrix block(std::vector<std::vector<Matrix>> const& vect2D);

    Vector& operator[](size_t index);
    Vector const& operator[](size_t index) const;

};


bool operator==(Matrix const& mat1, Matrix const& mat2);

Matrix operator+(Matrix const& mat1, Matrix const& mat2);

Matrix operator*(Matrix const& mat, double scal);

Matrix operator*(double scal, Matrix const& mat);

Vector operator*(Matrix const& mat, Vector const& vect);

Vector operator*(Vector const& vect, Matrix const& mat);

Matrix operator*(Matrix const& mat1, Matrix const& mat2);

double operator*(Vector const& v1, Vector const& v2);

Matrix operator-(Matrix const& mat1, Matrix const& mat2);

#endif