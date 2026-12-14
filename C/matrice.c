#include "matrice.h"
#include <string.h>

int NbZero(double nb){
    int c = 0;
    nb = nb*10;
    while(((int)nb%10!=0 || (int)(nb*10)%10!=0 || (int)(nb*100)%10!=0) && c<5){
        c++;
        nb = nb*10;
    }

    return c-1;
}


/// @brief crée un vecteur nul
/// @param taille La taille du vecteur
/// @param out Le vecteur de sortie
/// @return Un vecteur nul de taille NxN
Vector *VectNul(unsigned int taille, Vector *out){

    out->taille = taille;
    for(unsigned int i=0; i<taille; i++){
        out->data[i] = 0;
    }

    return out;
}


/// @brief Crée un vecteur à partir d'un tableau
/// @param tab Le tableau de valeur pour le vecteur
/// @param taille La taille du vecteur
/// @param out Le vecteur de sortie
/// @return Le vecteur crée à partir du tableau
Vector *createVect(const double *tab, unsigned int taille, Vector *out){
    
    out->taille = taille;
    for(unsigned int i=0; i<taille; i++){
        out->data[i] = tab[i];
    }

    return out;
}


/// @brief Affiche un vecteur
/// @param tab vecteur à afficher
void AfficherVect(const Vector *tab){

    for(int i=0; i<tab->taille; i++){
        int a = NbZero(tab->data[i]);
        switch(a){
            case 0 : printf("%.0f ", tab->data[i]);
                break;
            case 1 : printf("%.1f ", tab->data[i]);
                break;
            case 2 : printf("%.2f ", tab->data[i]);
                break;
            case 3 : printf("%.3f ", tab->data[i]);
                break;
            default : printf("%.0f ", tab->data[i]);
        }
    }
    printf("\n");

}


/// @brief Calcule la somme de 2 vecteurs
/// @param vect1 le 1er vecteur à additioner
/// @param vect2 le 2e vecteur à additioner
/// @param out le vecteur de sortie
/// @return L'addition des 2 vecteurs
Vector *SommeVect(const Vector *vect1, const Vector *vect2, Vector *out){
    if(vect1->taille != vect2->taille){
        printf("Vectors don't have the same size");
        exit(1);
    }

    out->taille = vect1->taille;
    for(int i=0; i< vect1->taille; i++){
        out->data[i] = vect1->data[i] + vect2->data[i];
    }

    return out;
}


/// @brief Calcule le produit scalaire entre 2 vecteurs
/// @param vect1 Le 1er vecteur
/// @param vect2 le 2e vecteur
/// @return La valeur du produit scalaire entre le 1er et le 2e vecteur
double ProductScalaire(const Vector *vect1, const Vector *vect2){
    double somme=0;
    if(vect1->taille == vect2->taille){
        for(int i=0; i<vect1->taille; i++){
            somme+=vect1->data[i]*vect2->data[i];
        }
    }else{
        printf("Vector don't have the same size");
        exit(1);
    }
    
    return somme;
}


/// @brief Fait le produit d'un vecteur par un scalaire
/// @param vect1 Le vecteur à multiplier
/// @param scalaire Le scalaire par lequel multiplier le vecteur
/// @param out le vecteur de sortie
/// @return Le vecteur produit
Vector *ProductVect(const Vector *vect1, double scalaire, Vector *out){
    out->taille = vect1->taille;
    for(int i=0; i<vect1->taille; i++){
        out->data[i] = vect1->data[i]*scalaire;
    }
    
    return out;
}


/// @brief Crée un vecteur composé d'autre vecteur
/// @param tab Un tableau de Vecteur
/// @param taille La taille du tableau de vecteur
/// @param out Le vecteur de sortie
/// @return Le vecteur composé par d'autres vecteurs
Vector *BlockVect(Vector *tab[], int taille, Vector *out){
    int longueur=0;
    for(int i=0; i<taille; i++){
        longueur += tab[i]->taille;
    }

    int compteur=0;
    for(int i=0; i<taille; i++){
        for(int j=0; j<tab[i]->taille; j++){
            out->data[compteur+j] = tab[i]->data[j];
        }
        compteur += tab[i]->taille;
    }

    return out;
}


/// @brief Crée un sous vecteur d'un vecteur
/// @param vect Le vecteur dont on veux un sous vecteur
/// @param debut L'index de debut du sous vecteur
/// @param fin L'indes de fin du sous vecteur
/// @param out Le vecteur de sortie
/// @return Le sous vecteur du vecteur passé en paramètre
Vector *subVect(const Vector *vect, int debut, int fin, Vector *out){
    if(fin>vect->taille){
        printf("Index out of range for subVector");
        exit(1);
    }


    for(int i=debut; i<fin; i++){
        out->data[i-debut] = vect->data[i];
    }

    return out;
}


/// @brief Calcule la norme d'un vecteur
/// @param vect Le vecteur dont on veut la norme
/// @return La valeur de la norme
double Norm(const Vector *vect){
    double somme=0;
    for(int i=0; i<vect->taille; i++){
        somme += vect->data[i]*vect->data[i];
    }
    return sqrt(somme);
}


/// @brief Transforme un vecteur en matrice
/// @param vect Le vecteur à transformer
/// @param sens le sens dans lequel mettre le vecteur c : colonne / r : ligne
/// @param out La matrice de sortie
/// @return La matrice crée à partir du vecteur
Matrix *VectToMat(const Vector *vect, char sens, Matrix *out){
    createMatrix(vect->data, 1, vect->taille, out);

    double buffer[vect->taille];
    Matrix temp = {1, vect->taille, buffer};

    if(sens=='c'){
        Transpose(out, &temp);
        copyMatrix(&temp, out);
    }else if(sens!='r'){
        printf("sens must be equal to \'r\' or \'c\'");
        exit(1);
    }
    return out;
}





/// @brief Crée une matrice vide, remplie de 0
/// @param ligne Nombre de ligne de la matrice
/// @param colonne Nombre de colonne de la matrice
/// @param out La matrice de sortie
/// @return Une matrice aloué en mémoire
Matrix *Zero(int ligne, int colonne, Matrix *out){
    
    out->ligne = ligne;
    out->colonne = colonne;

    for(int i=0; i<ligne; i++){
        for(int j=0; j<colonne; j++){
            INDEX(out, i, j) = 0;
        }
    }

    return out;
}


/// @brief transforme une matrice ordinaire en matrice sous forme de pointeur de pointeur
/// @param tab Tableau 2D qui va engendrer la matrice
/// @param ligne Nombre de ligne de la matrice
/// @param colonne Nombre de colonne de la matrice
/// @param out La matrice de sortie
/// @return La matrice comme un pointeur de pointeur
Matrix *createMatrix(double *tab, unsigned int ligne, unsigned int colonne, Matrix *out){

    Zero(ligne, colonne, out);
    
    int c=0;
    for(unsigned int i=0; i<ligne; i++){
        for(unsigned int j=0; j<colonne; j++){
            INDEX(out, i, j) = tab[c];
            c++;
        }
    }

    return out;
}


/// @brief Affiche une matrice
/// @param tab La matrice à afficher
void AfficherMat(const Matrix *tab){
    for(int i=0; i<tab->ligne; i++){
        for(int j=0; j<tab->colonne; j++){
            int a = NbZero(INDEX(tab, i, j));
            switch(a){
                case 0 : printf("%.0f ", INDEX(tab, i, j));
                    break;
                case 1 : printf("%.1f ", INDEX(tab, i, j));
                    break;
                case 2 : printf("%.2f ", INDEX(tab, i, j));
                    break;
                case 3 : printf("%.3f ", INDEX(tab, i, j));
                    break;
                case 4 : printf("%.4f ", INDEX(tab, i, j));
                    break;
                default : printf("%d ", (int)INDEX(tab, i, j));
            }
        }
        printf("\n");
    }
}


/// @brief Crée une copie d'une matrice
/// @param mat La matrice à copier
/// @param out La matrice de sortie
/// @return La copie de la matrice passée en paramètre
Matrix *copyMatrix(const Matrix *mat, Matrix *out){
    out->ligne = mat->ligne;
    out->colonne = mat->colonne;

    for(int i=0; i<mat->ligne; i++){
        for(int j=0; j<mat->colonne; j++){
            INDEX(out, i, j) = INDEX(mat, i, j);
        }
    }
    return out;
}


/// @brief Créer la matrice identité
/// @param taille La taille de la matrice carée
/// @param out La matrice de sortie
/// @return La matrice identité de taille NxN
Matrix *Identity(int taille, Matrix *out){

    out->ligne = taille;
    out->colonne = taille;

    for(int i=0; i<taille; i++){
        for(int j=0; j<taille; j++){
            if(i==j){
                INDEX(out, i, j)=1;
            }else{
                INDEX(out, i, j)=0;
            }
        }
    }

    return out;
}


/// @brief Fait le produit d'une matrice avec un scalaire
/// @param mat La matrice à multiplier
/// @param scalaire Le nombre par lequel multiplier la matrice
/// @return Une matrice étant le résultat du produit d'une matrice et d'un scalaire
/// @param out La matrice de sortie
Matrix *Product(const Matrix *mat, double scalaire, Matrix *out){

    out->ligne = mat->ligne;
    out->colonne = mat->colonne;

    for(int i=0; i<mat->ligne; i++){
        for(int j=0; j<mat->colonne; j++){
            INDEX(out, i, j) = INDEX(mat, i, j)*scalaire;
        }
    }
    return out;
}


/// @brief Renvoie la transposé d'une matrice
/// @param mat La matrice qu'il faut transposé
/// @param out La matrice de sortie
/// @return la transposé de la matrice
Matrix *Transpose(const Matrix *mat, Matrix *out){

    out->ligne = mat->colonne;
    out->colonne = mat->ligne;

    for(int i=0; i<mat->ligne; i++){
        for(int j=0; j<mat->colonne; j++){
            INDEX(out, j, i) = INDEX(mat, i, j);
        }
    }
    return out;

}


/// @brief Fait la multiplication de 2 matrices
/// @param mat1 1er matrice à multiplier
/// @param mat2 2e matrice à multiplier
/// @param out La matrice de sortie
/// @return La matrice produit des deux matrices d'entrée
Matrix *ProductMatrix(const Matrix *mat1, const Matrix *mat2, Matrix *out){

    if(mat1->colonne==mat2->ligne){
        out->ligne = mat1->ligne;
        out->colonne = mat2->colonne;

        double somme;
        for(int i=0; i<mat1->ligne;i++){
            for(int j=0; j<mat2->colonne;j++){
                somme=0;
                for(int k=0; k<mat2->ligne;k++){
                    somme+=INDEX(mat1, i, k)*INDEX(mat2, k, j);
                }
                INDEX(out, i, j)=somme;
            }
        }

        return out;
    }else{
        printf("Erreur : dimensions incompatibles pour le produit matriciel.\n");
        exit(1);
    }
    
}

/// @brief Creer la multiplication de plusieurs matrices
/// @param tab le tableau de matrice à multiplier
/// @param taille la taille du tableau de matrice
/// @param out la matrice de sortie
/// @return la matrice produit des matrices d'entrée
Matrix *ProductMatrixMultiple(Matrix *tab[], int taille, Matrix *out){
    double buffer[9*9];
    Matrix temp = {9, 9, buffer};

    copyMatrix(tab[0], out);
    for(int i=1; i<taille; i++){
        ProductMatrix(out, tab[i], &temp);
        copyMatrix(&temp, out);
    }
    return out;
}


/// @brief Creer la somme de plusieurs matrices
/// @param tab le tableau de matrice à additioner
/// @param taille la taille du tableau de matrice
/// @param out la matrice de sortie
/// @return la matrice somme des matrices d'entrée
Matrix *SommeMatrixMultiple(Matrix *tab[], int taille, Matrix *out){
    INIT_MAT(temp, tab[0]->ligne, tab[0]->colonne);

    copyMatrix(tab[0], out);
    for(int i=1; i<taille; i++){
        SommeMatrix(out, tab[i], &temp);
        copyMatrix(&temp, out);
    }
    return out;
}


/// @brief Additionne 2 matrices entre elles
/// @param mat1 1er matrice à additionner
/// @param mat2 2er matrice à additionner
/// @param out La matrice de sortie
/// @return La matrice somme des deux matrices d'entrée
Matrix *SommeMatrix(const Matrix *mat1, const Matrix *mat2, Matrix *out){
    Zero(mat1->ligne, mat1->colonne, out);

    if(mat1->ligne == mat2->ligne && mat1->colonne == mat2->colonne){
        for(int i=0; i<mat1->ligne; i++){
            for(int j=0; j<mat1->colonne; j++){
                INDEX(out, i, j) = INDEX(mat1, i, j)+INDEX(mat2, i, j);
            }
        }
    }
    
    return out;
}


/// @brief calcule le produit entre une matrice et un vecteur
/// @param mat La matrice à multiplié
/// @param vect Le vecteur à multiplier
/// @param sens 'r' : right / 'l' : left => faire matrice*vecteur / vecteur*matrice
/// @param out La matrice de sortie
/// @return Le vecteur produit de la matrice et du vecteur
Vector *ProductMatrixVector(const Matrix *mat, const Vector *vect, char sens, Vector *out){
    double somme;
    int longueur=0;
    if(sens=='r'){
        longueur=mat->ligne;
    }else if(sens=='l'){
        longueur=mat->colonne;
    }else{
        printf("Erreur : dimensions incompatibles pour le produit entre le vecteur et la matrice.\n");
        exit(1);
    }

    out->taille = longueur;

    if(sens=='r'){
        for(int i=0; i<longueur; i++){
            somme=0;
            for(int j=0; j<vect->taille; j++){
                somme+=INDEX(mat, i, j)*vect->data[j];
            }
            out->data[i]=somme;
        }
    }else if(sens=='l'){
        for(int i=0; i<longueur; i++){
            somme=0;
            for(int j=0; j<vect->taille; j++){
                somme+=INDEX(mat, j, i)*vect->data[j];
            }
            out->data[i]=somme;
        }
    }
    
    return out;
    
}

/// @brief Retourne la trace d'une matrice carré
/// @param mat la matrice dont il faut la trace
/// @return la valeur de la trace
double Trace(const Matrix *mat){
    double trace = 0;

    if(mat->ligne==mat->colonne){
        for(int i=0; i<mat->ligne; i++){
            trace+=INDEX(mat, i, i);
        }
    }else{
        printf("Matrix is not square");
        exit(1);
    }
    
    return trace;
}


/// @brief Crée une matrice par block composé de Matrice
/// @param tab Un tableau de matrice
/// @param taille La taille du tableau de matrice
/// @param sens r : met les matrices en lignes / c : met les matrices en colonnes
/// @param out La matrice de sortie
/// @return La matrice par block resultante 
Matrix *BlockMat(Matrix *tab[], int taille, char sens, Matrix *out){
    bool testCol = true;
    bool testLigne = true;
    int nbCol = tab[0]->colonne;
    int nbLigne = tab[0]->ligne;
    int compteur=0;
    for(int i=1; i<taille; i++){
        if(tab[i]->colonne != nbCol){
            testCol = false;
        }else if(sens=='c'){
            nbLigne += tab[i]->ligne;
        }
        if(tab[i]->ligne != nbLigne){
            testLigne = false;
        }
        else if(sens=='r'){
            nbCol += tab[i]->colonne;
        }
    }
    Zero(nbLigne, nbCol, out);
    if(sens=='c' && testCol){
        for(int i=0; i< taille; i++){
            for(int j=0; j<tab[i]->ligne; j++){
                for(int k=0; k<tab[i]->colonne; k++){
                    INDEX(out, compteur+j, k) = INDEX(tab[i], j, k);
                }
            }
            compteur+=tab[i]->ligne;
        }
    }else if(sens=='r' && testLigne){

        for(int i=0; i< taille; i++){
            for(int j=0; j<tab[i]->ligne; j++){
                for(int k=0; k<tab[i]->colonne; k++){
                    INDEX(out, j, compteur+k) = INDEX(tab[i], j, k);
                }
            }
            compteur+=tab[i]->colonne;
        }
    }else{
        printf("Erreur : dimensions incompatibles pour la construction de la matrice par block.\n");
        exit(1);
    }

    return out;
}


/// @brief Crée une sous matrice d'une matrice actuel
/// @param mat La matrice dont on veut la sous matrice
/// @param debutLigne Le début de la ligne de la sous matrice
/// @param finLigne La fin de la ligne de la sous matrice
/// @param debutCol Le début de la colonne de la sous matrice
/// @param finCol La fin de la colonne de la sous matrice
/// @param out La matrice de sortie
/// @return la sous matrice de la matrice d'entrée
Matrix *subMatrix(const Matrix *mat, int debutLigne, int finLigne, int debutCol, int finCol, Matrix *out){
    Zero(finLigne-debutLigne, finCol-debutCol, out);
    
    if(finLigne <= mat->ligne && finCol <= mat->colonne && debutLigne < finLigne && debutCol < finCol){
        for(int i=debutLigne; i<finLigne; i++){
            for(int j=debutCol; j<finCol; j++){
                INDEX(out, i-debutLigne, j-debutCol) = INDEX(mat, i, j);
            }
        }
    }else{
        printf("Index is out of range for subMatrix\n");
        exit(1);
    }
    return out;
}


/// @brief Calcule l'inverse d'une matrice
/// @param mat La matrice dont on veut l'inverse
/// @param out La matrice de sortie
/// @return La matrice inverse de la matrice d'entrée
Matrix *Inverse(const Matrix *mat, Matrix *out){
   int taille=0;
    if(mat->ligne==mat->colonne){
        taille = mat->ligne;
   }else{
        printf("Matrix is not inversible");
        exit(1);
   }

   INIT_MAT(copy, taille, taille);
   
   copyMatrix(mat, &copy);
   Identity(taille, out);
   double ratio;

    for(int i=0; i<taille; i++){
        // --- 1. RECHERCHE DU PIVOT MAXIMUM (Stabilité) ---
        double maxVal = fabs(INDEX(&copy, i, i));
        int maxRow = i;
        for (int k = i + 1; k < taille; k++) {
            if (fabs(INDEX(&copy, k, i)) > maxVal) {
                maxVal = fabs(INDEX(&copy, k, i));
                maxRow = k;
            }
        }

        // --- 2. VÉRIFICATION DE SINGULARITÉ ---
        if (maxVal < 1e-12) {
            printf("Erreur : Matrice singulière ou mal conditionnée.\n");
            exit(1); 
        }

        // --- 3. ÉCHANGE DES LIGNES (si nécessaire) ---
        if (maxRow != i) {
            for (int k = 0; k < taille; k++) {
                // Échange dans la matrice de travail
                double temp = INDEX(&copy, i, k);
                INDEX(&copy, i, k) = INDEX(&copy, maxRow, k);
                INDEX(&copy, maxRow, k) = temp;
                // Échange dans la matrice résultat (Identité au départ)
                temp = INDEX(out, i, k);
                INDEX(out, i, k) = INDEX(out, maxRow, k);
                INDEX(out, maxRow, k) = temp;
            }
        }

        for(int j=0; j<taille; j++){
            if(i!=j && INDEX(&copy, j, i)!=0){
                ratio = INDEX(&copy, j, i)/INDEX(&copy, i, i);
                for(int k=0; k<2*taille; k++){
                    if(k<taille){
                        INDEX(&copy, j, k) = INDEX(&copy, j, k) - ratio * INDEX(&copy, i, k);
                    }else{
                        INDEX(out, j, k-taille) = INDEX(out, j, k-taille) - ratio * INDEX(out, i, k-taille);
                    }
                }
            }
        }
    }


    for(int i=0; i<taille; i++){
        for(int j=0; j<taille; j++){
            if(INDEX(&copy, i, i)!=0){
                INDEX(out, i, j) = INDEX(out, i, j) / INDEX(&copy, i, i);
            }
        }
    }

    return out;

}


/// @brief Calcule le determinant d'une matrice
/// @param mat La matrice dont on veut le determinant
/// @return La valeur du determinant
double det(const Matrix *mat){
    int taille=0;
    if(mat->ligne==mat->colonne){
        taille = mat->ligne;
   }else{
        printf("Determinant is impossible for not square matrix");
        exit(1);
   }

    INIT_MAT(copy, taille, taille);
    
    copyMatrix(mat, &copy);

    double ratio;
    double det=1;

    for(int i=0; i<taille; i++){
        for(int j=0; j<taille; j++){
            if(i<j && INDEX(&copy, j, i)!=0){
                ratio = INDEX(&copy, j, i)/INDEX(&copy, i, i);
                for(int k=0; k<taille; k++){
                    INDEX(&copy, j, k) = INDEX(&copy, j, k) - ratio * INDEX(&copy, i, k);
                }
            }
        }
    }

    for(int i=0; i<taille; i++){
        det = det * INDEX(&copy, i, i);
    }

    return det;
}


/// @brief Savoir si deux matrices sont environ égale
/// @param mat1 La 1er matrice à tester
/// @param mat2 La 2e matrice à tester
/// @return true / false si les matrices sont proches
bool isNear(const Matrix *mat1, const Matrix *mat2){
    bool isnear = true;
    if(mat1->ligne == mat2->ligne && mat1->colonne == mat2->colonne){
        for(int i=0; i<mat1->ligne; i++){
            for(int j=0; j<mat1->colonne; j++){
                if(fabs(INDEX(mat1, i, j)-INDEX(mat2, i, j)) > pow(10, -7)){
                    isnear = false;
                }
            }
        }
    }else{
        printf("The matrix don't have the same size\n");
        exit(1);
    }
    return isnear;
}


/// @brief Fait la puissance d'une matrice
/// @param mat La matrice à mettre à la puissance
/// @param expos L'exposant de la matrice
/// @param out La matrice de sortie
/// @return La matrice resultante de la puissance
Matrix *MatPow(const Matrix *mat, uint16_t expos, Matrix *out){
    if(mat->ligne!=mat->colonne){
        printf("Matrix need to be square for pow");
        exit(1);
    }

    INIT_MAT(copy, mat->ligne, mat->colonne);
    INIT_MAT(temp, mat->ligne, mat->colonne);
    
    Identity(mat->ligne, out);
    copyMatrix(mat, &copy);

    while(expos!=0){
        if((expos & 0x0001) == 1){
            ProductMatrix(out, &copy, &temp);
            copyMatrix(&temp, out);
            
        }
        ProductMatrix(&copy, &copy, &temp);
        copyMatrix(&temp, &copy);
        expos = expos >> 1;
    }

    return out;

}


void formatMatrixName(const char *prefix, const char *rawTag, char *out){
    char tag[32];
    if(prefix == NULL || rawTag == NULL || out == NULL){
        return;
    }
    sscanf(rawTag, "%s", tag);
    strcpy(out, prefix);
    strcat(out, "_");
    strcat(out, tag);
}


