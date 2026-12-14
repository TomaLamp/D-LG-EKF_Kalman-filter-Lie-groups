#include <iostream>
#include <cstdio>
#include "matrice.hpp"

using namespace std;


/// @brief Crée un vecteur vide
Vector::Vector(){
    vect={};
}


/// @brief Crée un vecteur nul
/// @param taille La taille du vecteur
Vector::Vector(int taille){
    vect=vector<double>(taille);
}


/// @brief Crée un vecteur avec un vecteur<double>
/// @param vector Le vecteur qui sera transformé en Vector
Vector::Vector(vector<double> const& vector){
    vect=vector;
}


/// @brief Retourne la taille du vecteur
/// @return La taille du vecteur
int Vector::size() const{
    return vect.size();
}


/// @brief Rajoute un element dans la matrice en, augmantant sa taille
/// @param element l'element qui sera rajouté dans la matrice
void Vector::push_back(double element){
    vect.push_back(element);
}


/// @brief Affiche le vecteur
void Vector::print() const{
    for(int i=0; i<vect.size(); i++){
        cout << vect[i] << " ";
    }
    cout << endl;
}


/// @brief Retourne la valeur a un index
/// @param index l'index de la valeur que l'on veut
/// @return La valeur à l'index entré en pramètre
double Vector::getValue(int index) const{
    if(index >= vect.size()){
        cout << "Index out of range" << endl;
        std::terminate();
    }
    return vect[index];
}


/// @brief fait le produit scalaire de 2 vecteur
/// @param vecteur le vecteur avec lequel on veut faire le produit scalaire
/// @return Le produit scalaire des 2 vecteurs
double Vector::produitScalaire(Vector const& vecteur) const{
    double result=0;
    if(vect.size()==vecteur.size()){
        for(int i=0; i<vect.size(); i++){
            result += vect[i] * vecteur.getValue(i);
        }
    }else{
        cout << "Vector don't have the same size" << endl;
        std::terminate();
    }

    return result;
}


/// @brief Fait le produit d'un vecteur et d'un sclaire
/// @param scal le scalire à multiplier au vecteur 
/// @return le produit du vecteur et du scalaire
Vector Vector::ProductVectAndScal(double scal) const{
    Vector result = Vector(vect.size());
    for(int i=0; i<vect.size(); i++){
        result[i] = vect[i] * scal;
    }
    return result;
}


/// @brief Trouve la norme d'un vecteur
/// @param vect Le vecteur dont on veut la norme
/// @return La valeur de la norme du vecteur
double Vector::Norm() const{
    double somme=0;
    for(int i=0; i<vect.size(); i++){
        somme += vect[i]*vect[i];
    }
    return sqrt(somme);
}


/// @brief Crée un sous vecteur d'un vecteur deja existant
/// @param vect Le vecteur dont on veut un sous vecteur
/// @param vLigne l'indice de début et de fin du sous vecteur
/// @return Le sous vecteur voulu
Vector Vector::sub(vector<int> const& vLigne) const{
    Vector result;

    if(vLigne.size() != 2 || vLigne[0] > vect.size() || vLigne[1] > vect.size()){
        cout << "Return sub vector is impossible" << endl;
        std::terminate();
    }

    for(int i=vLigne[0]; i<vLigne[1]; i++){
        result.push_back(vect[i]);
    }
    return result;
}


/// @brief Crée un vecteur composé d'autre vecteur
/// @param vect Un vecteur composé de veteur
/// @return Le vecteur crée par d'autres vecteur
Vector Vector::block(vector<Vector> const& vect){
    Vector result;
    for(int i=0; i<vect.size(); i++){
        for(int j=0; j<vect[i].size(); j++){
            result.push_back(vect[i][j]);
        }
    }
    return result;
}


/// @brief l'operateur [] pour retourner la valeur à un certain indice
/// @param index l'index de la valeur que l'on veut
/// @return la valeur à l'index voulue
double& Vector::operator[](size_t index){
    if(index >= vect.size()){
        cout << "Index out of range" << endl;
        std::terminate();
    }
    return vect[index];
}


double const& Vector::operator[](size_t index) const{
    if(index >= vect.size()){
        cout << "Index out of range" << endl;
        std::terminate();
    }
    return vect[index];
}

Vector operator*(Vector const& vect, double scal){
    return vect.ProductVectAndScal(scal);
}

Vector operator*(double scal, Vector const& vect){
    return vect.ProductVectAndScal(scal);
}



/// @brief Initialise une matrice vide
Matrix::Matrix(){
    mat = {{}} ;
}


/// @brief initialise une matrice de taille lignes x colonnes
/// @param lignes le nombre de lignes de la matrice
/// @param colonnes le nombre de colonnes de la matrice
Matrix::Matrix(int lignes, int colonnes){
    Vector vect(colonnes);
    for(int i=0; i<lignes; i++){
        mat.push_back(vect);
    }
}


/// @brief initialise une matrice avec un vecteur 2D
/// @param vect2D Le vecteur 2D qui donnera les valeurs à la matrice
Matrix::Matrix(vector<vector<double>> const& vect2D){
    bool test = true;
    int value = vect2D[0].size();
    for(int i=0; i<vect2D.size() && test; i++){
        if(vect2D[i].size()!=value){
            test = false;
        }
    }
    
    if(test){
        Vector vect(vect2D[0].size());
        for(int i=0; i<vect2D.size(); i++){
            for(int j=0; j<vect2D[0].size(); j++){
                vect[j] = vect2D[i][j];
                
            }
            mat.push_back(vect);
        }
    }else{
        cout << "It's not a Matrix with a good size " << endl;
        std::terminate();
    }
    
}


/// @brief initialise une matrice avec un vecteur de Vector
/// @param vect2D Le vecteur de Vector qui donnera les valeurs à la matrice
Matrix::Matrix(vector<Vector> const& vect2D){
    bool test = true;
    int value = vect2D[0].size();
    for(int i=0; i<vect2D.size() && test; i++){
        if(vect2D[i].size()!=value){
            test = false;
        }
    }
    
    if(test){
        mat = vect2D;
    }else{
        cout << "It's not a Matrix with a good size " << endl;
        std::terminate();
    }
    
}


/// @brief Retourne la taille d'une dimension de la matrice
/// @param param la dimension voulue, 0 : lignes / 1 : colonnes
/// @return retourne la taille d'une des 2 dimensions
int Matrix::getSize(int param) const{
    int size = 0;
    if(param==0){
        size = mat.size();
    }else if(param==1){
        size = mat[0].size();
    }else{
        cout << "Matrix is a 2D vector, size must be <2" << endl;
        std::terminate();
    }

    return size;
}


/// @brief Retourne la shape d'une matrice, ces dimension
/// @return un tuple avec le nombre de lignes et le nombre de colonnes
tuple<int, int> Matrix::shape() const{
    tuple<int, int> result = make_tuple(mat.size(), mat[0].size());
    return result;
}


/// @brief initialise une valeur d'un element de la matrice
/// @param ligne l'indice de la ligne de la valeur à changer
/// @param colonne l'indice de la colonne de la valeur à changer
/// @param value la nouvelle valeur à mettre dans la matrice
void Matrix::setValue(int ligne, int colonne, int value){
    mat[ligne][colonne] = value;
}


double Matrix::getValue(int ligne, int colonne) const{
    return mat[ligne][colonne];
}


/// @brief Affiche la matrice
void Matrix::print() const{
    for(int i=0; i<mat.size(); i++){
        for(int j=0; j<mat[i].size(); j++){
            if(abs(mat[i][j]) < pow(10, -13)){
                cout << "0 ";
            }else{
                cout << mat[i][j] << " ";
            }
        }
        cout << endl;
    }
}

void Matrix::printWithLabel(const char* label) const{
    if(label == nullptr){
        print();
        return;
    }
    char header[128];
    std::sprintf(header, label);
    std::printf(header);
    std::printf("\n");
    print();
}


/// @brief Teste si les matrices sont égales
/// @param matrice La matrice à comparé avec l'instance courante
/// @return true si egale / false sinon
bool Matrix::estEgale(Matrix const& matrice) const{
    bool test = true;
    if(mat.size()==matrice.mat.size() && mat[0].size()==matrice.mat[0].size()){
        for(int i=0; i<mat.size(); i++){
            for(int j=0; j<mat[i].size(); j++){
                if(mat[i].getValue(j)!=matrice.mat[i].getValue(j)){
                    test = false;
                }
            }
        }
    }else{
        test = false;
    }
    return test;
}


/// @brief Fait la somme de 2 matrices
/// @param matrice La matrice à sommer à l'instance courante
/// @return La matrice resultante de la somme
Matrix Matrix::sommeMatrix(Matrix const& matrice) const{
    Matrix result;
    if(mat.size()==matrice.mat.size() && mat[0].size()==matrice.mat[0].size()){
        vector<vector<double>> vect2D(mat.size(), vector<double>(mat[0].size()));
        for(int i=0; i<mat.size(); i++){
            for(int j=0; j<mat[i].size(); j++){
                vect2D[i][j] = mat[i].getValue(j) + matrice.mat[i].getValue(j);
            }
        }
        result = vect2D;
    }else{
        cout << "Matrix with different size" << endl;
        std::terminate();
    }

    return result;
}


/// @brief Fait le produit d'une matrice et d'un scalaire
/// @param scal le scalaire à multiplier à la matrice
/// @return la matrice resultante de la multiplication
Matrix Matrix::produitScal(double scal) const{
    vector<vector<double>> vect2D(mat.size(), vector<double>(mat[0].size()));
    for(int i=0; i<mat.size(); i++){
        for(int j=0; j<mat[0].size(); j++){
            vect2D[i][j] = scal * mat[i].getValue(j);
        }
    }

    Matrix result(vect2D);
    return result;
}


/// @brief Fait le produit d'une matrice et d'un vecteur
/// @param vect le vecteur à multiplier
/// @param sens le sens de la multiplication, true : mat x vect / false : vect x mat
/// @return la matrice résultante de la multiplication
Vector Matrix::produitMatVect(Vector const& vect, bool sens) const{
    Vector result;
    double somme=0;
    if(vect.size()==mat[0].size() && sens == true){
        for(int i=0; i<mat.size(); i++){
            for(int j=0; j<mat[0].size(); j++){
                somme += mat[i].getValue(j) * vect.getValue(i);
            }
            result.push_back(somme);
            somme=0;
        }
    }else if(vect.size()==mat.size() && sens == false){
        for(int i=0; i<mat[0].size(); i++){
            for(int j=0; j<mat.size(); j++){
                somme += mat[j].getValue(i) * vect.getValue(j);
            }
            result.push_back(somme);
            somme=0;
        }
    }else{
        cout << "Incompatibility size between matrix and vector" << endl;
        std::terminate();
    }

    return result;
}


/// @brief Fait le produit de 2 matrices
/// @param matrice la matrice multiplié à l'instance courante
/// @return la matrice résultante de la multiplication
Matrix Matrix::produitMat(Matrix const& matrice) const{
    Matrix result;
    double somme=0;
    if(mat[0].size()==matrice.mat.size()){
        vector<vector<double>> vect2D(mat.size(), vector<double>(matrice.mat[0].size()));
        for(int i=0; i<mat.size(); i++){
            for(int j=0; j<matrice.mat[0].size(); j++){
                for(int k=0; k<mat[0].size(); k++){
                    somme += mat[i].getValue(k) * matrice.mat[k].getValue(j);
                }
                vect2D[i][j] = somme;
                somme=0;
            }
        }
        result = vect2D;
    }else{
        cout << "Incompatibility size between matrix and matrix for product" << endl;
        std::terminate();
    }
    
    return result;
}


/// @brief Fait la transposé de la matrice
/// @return la matrice resultante de la transposé
Matrix Matrix::T() const{
    vector<vector<double>> vect2D(mat[0].size(), vector<double>(mat.size()));
    for(int i=0; i<mat.size(); i++){
        for(int j=0; j<mat[0].size(); j++){
            vect2D[j][i] = mat[i][j];
        }
    }
    Matrix result(vect2D);
    return result;
}


/// @brief Fait la trace de la matrice
/// @return la valeur de la trace de la matrice
double Matrix::Trace() const{
    double trace=0;
    if(mat.size()==mat[0].size()){
        for(int i=0; i<mat.size(); i++){
            for(int j=0; j<mat[0].size(); j++){
                if(i==j){
                    trace += mat[i][j];
                }
            }
        }
    }else{
        cout << "It's not square Matrix, can't return Trace" << endl;
        std::terminate();
    }
    
    return trace;
}


/// @brief Retourne une sous matrice de la matrice courante
/// @param vLigne vecteur contenant l'indice de debut et de fin des lignes que l'on veut
/// @param vColonne vecteur contenant l'indice de debut et de fin des colonnes que l'on veut
/// @return La sous matrices de l'objet courant
Matrix Matrix::sub(vector<int> const& vLigne, vector<int> const& vColonne) const{
    if(vLigne.size() > 2 || vColonne.size() > 2 || vLigne.size() < 1 || vColonne.size() < 1){
        cout << "Too much or not enough argument for subMatrix" << endl;
        std::terminate();
    }

    int ligneFin = vLigne.size() == 1 ? vLigne[0] + 1 : vLigne[1];
    int colonneFin = vColonne.size() == 1 ? vColonne[0] + 1 : vColonne[1];

    Matrix result(ligneFin-vLigne[0], colonneFin-vColonne[0]);
    for(int i=vLigne[0]; i<ligneFin; i++){
        for(int j=vColonne[0]; j<colonneFin; j++){
            result[i-vLigne[0]][j-vColonne[0]] = mat[i][j];
        }
    }
    return result;
}


/// @brief Calcule le determinant de la matrice
/// @return La valeur du determinant de la matrice
double Matrix::det() const{
    return determinant(*this);
}


/// @brief Calcule le determinant d'une matrice
/// @param mat La matrice dont on veut calculer le determinant
/// @return La valeur du determinant
double Matrix::determinant(Matrix const& mat){
    if(mat.getSize(0) == 2){
        return mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0];
    }

    double det = 0;
    for(int i=0; i<mat.getSize(0); i++){
        Matrix subMat = block({{mat.sub({0, i}, {1, mat.getSize(0)})},{mat.sub({i+1, mat.getSize(0)}, {1, mat.getSize(0)})}});
        det += pow(-1, i) * mat[i][0] * determinant(subMat);
    }
    return det;
}


/// @brief Trouve l'inverse d'une matrice
/// @return La matrice inverse de l'objet courant
Matrix Matrix::inv() const{
    if(this->det() == 0){
        cout << "Matrix is not inversible" << endl;
        std::terminate();
    }
    int n = mat.size();
    Matrix copy(mat);
    Matrix eye = Identity(n);
    double ratio;

    for(int i=0; i<n; i++){
        for(int j=0; j<n; j++){
            if(i!=j && copy[j][i]!=0){
                ratio = copy[j][i]/copy[i][i];
                for(int k=0; k<2*n; k++){
                    if(k<n){
                        copy[j][k] = copy[j][k] - ratio * copy[i][k];
                    }else{
                        eye[j][k-n] = eye[j][k-n] - ratio * eye[i][k-n];
                    }
                }
            }
        }
    }

    for(int i=0; i<n; i++){
        for(int j=0; j<n; j++){
            if(copy[i][i]!=0){
                eye[i][j] = eye[i][j] / copy[i][i];
            }
        }
    }

    return eye;

}


/// @brief Savoir si 2 matrices sont proches
/// @param matrice la matrice à comparer
/// @return true / false : en fonction de si les matrices sont proches
bool Matrix::near(Matrix const& matrice) const{
    bool test = true;
    if(mat.size()==matrice.mat.size() && mat[0].size()==matrice.mat[0].size()){
        for(int i=0; i<mat.size(); i++){
            for(int j=0; j<mat[i].size(); j++){
                if(abs(mat[i][j] - matrice.mat[i][j]) > pow(10, -10)){
                    test = false;
                }
            }
        }
    }else{
        test = false;
    }
    return test;
}


/// @brief Transforme une matrice avec un coté de 1 en vecteur
/// @return Le vecteur resultant de la transformation de la matrice
Vector Matrix::vect() const{
    int IndexI = 0;
    int IndexJ = 0;
    Vector result;
        
    if(mat.size()!=1 && mat[0].size()!=1){
        cout << "This matrix can't be transform to vector" << endl;
        std::terminate();
    }

    for(int i=0; i<mat.size(); i++){
        for(int j=0; j<mat[0].size(); j++){
            result.push_back(mat[i][j]);
        }
    }

    return result;
}


/// @brief Retourne la matrice identité d'un taille donnée
/// @param taille La taille de la matrice identité
/// @return la matrice identité voulue
Matrix Matrix::Identity(int taille){
    vector<vector<double>> vect2D(taille, vector<double>(taille, 0));
    for(int i=0; i<taille; i++){
        for(int j=0; j<taille; j++){
            if(i==j){
                vect2D[i][j]=1;
            }
        }
    }
    Matrix result(vect2D);
    return result;
}


/// @brief Crée une matrice par bloc composé d'autre matrices
/// @param vect2D Un vecteur 2D composé de matrice
/// @return La matrice construite par bloc
Matrix Matrix::block(vector<vector<Matrix>> const& vect2D){
    int somme = 0;
    int test = vect2D[0][0].getSize(0);
    int testsomme=0;
    int sommeVert = 0;

    for(int i=0; i<vect2D.size(); i++){
        if(vect2D[i][0].getSize(0)!=0){
            test = vect2D[i][0].getSize(0);
            for(int j=0; j<vect2D[i].size(); j++){
                somme += vect2D[i][j].getSize(1);

                if(vect2D[i][j].getSize(0) != test){
                    cout << "the matrix can't create block matrix" << endl;
                    std::terminate();
                }
            }
            
            
            if(testsomme==0){
                testsomme = somme;
            }else if(somme != testsomme){
                cout << "the matrix can't create block matrix" << endl;
                std::terminate();
            }
            sommeVert += test;
            somme = 0;
        }
    }


    int ligne = 0;
    int colonne = 0;
    Matrix result(sommeVert, testsomme);
    for(int i=0; i<vect2D.size(); i++){
        for(int j=0; j<vect2D[i].size(); j++){
            if(vect2D[i][j].getSize(0)!=0){
                for(int k=0; k<vect2D[i][j].getSize(0); k++){
                    for(int l=0; l<vect2D[i][j].getSize(1); l++){
                        result[k+ligne][l+colonne] = vect2D[i][j][k][l];
                    }
                }
                colonne+=vect2D[i][j].getSize(1);
            } 
        }
        ligne+=vect2D[i][0].getSize(0);
        colonne = 0;
    }


    return result;
}


/// @brief Rerourne la ligne choisie
/// @param index l'index de la ligne
/// @return le vecteur de la ligne choisie
Vector& Matrix::operator[](size_t index) {
    return mat[index];
}

Vector const& Matrix::operator[](size_t index) const {
    return mat[index];
}


/// @brief teste si 2 matrices sont egales
/// @param mat1 1er matrice à comparer
/// @param mat2 2e matrices à comparer
/// @return true si les 2 matrices sont egales
bool operator==(Matrix const& mat1, Matrix const& mat2){
    return mat1.estEgale(mat2);
}


/// @brief Additionne 2 matrices
/// @param mat1 la 1er matrice à additionner
/// @param mat2 la 2e matrice à additionner
/// @return la matrice resultante de la somme
Matrix operator+(Matrix const& mat1, Matrix const& mat2){
    return mat1.sommeMatrix(mat2);
}


/// @brief Fait la mutiplication d'une matrice et d'un scalaire
/// @param mat la matrice à multiplier
/// @param scal le scalaire à multiplier à la matrice
/// @return la matrice resultante du produit
Matrix operator*(Matrix const& mat, double scal){
    return mat.produitScal(scal);
}


/// @brief Fait la mutiplication d'une matrice et d'un scalaire
/// @param scal le scalaire à multiplier à la matrice
/// @param mat la matrice à multiplier
/// @return la matrice resultante du produit 
Matrix operator*(double scal, Matrix const& mat){
    return mat.produitScal(scal);
}

/// @brief Fait la mutiplication d'une matrice et d'un vecteur
/// @param mat la matrice à multiplier
/// @param vect le vecteur à multiplier à la matrice
/// @return la matrice resultante du produit
Vector operator*(Matrix const& mat, Vector const& vect){
    return mat.produitMatVect(vect, true);
}


/// @brief Fait la mutiplication d'une matrice et d'un vecteur
/// @param vect le vecteur à multiplier à la matrice
/// @param mat la matrice à multiplier
/// @return la matrice resultante du produit
Vector operator*(Vector const& vect, Matrix const& mat){
    return mat.produitMatVect(vect, false);
}


/// @brief Fait la mutiplication d'une matrice et d'une autre matrice
/// @param mat1 la 1er matrice à multiplier
/// @param mat2 la 2e matrice à multiplier
/// @return la matrice resultante du produit
Matrix operator*(Matrix const& mat1, Matrix const& mat2){
    return mat1.produitMat(mat2);
}


/// @brief Fait le produit scalaire de 2 vecteurs
/// @param v1 1er vecteur
/// @param v2 2e vecteur
/// @return le produit sclaire des 2 vecteurs
double operator*(Vector const& v1, Vector const& v2){
    return v1.produitScalaire(v2);
    
}


/// @brief Fait la soustraction de 2 matrices
/// @param mat1 la 1er matrice
/// @param mat2 la matrice à soustraire à la 1er
/// @return la matrice resultante de la soustraction
Matrix operator-(Matrix const& mat1, Matrix const& mat2){
    return mat1.sommeMatrix(mat2.produitScal(-1));
}
