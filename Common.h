#ifndef ENGINE_COMMON_H
#define ENGINE_COMMON_H

#define _USE_MATH_DEFINES
#include <cmath>
#include <vector>
#include "Eigen/Dense"
#include "Eigen/Sparse"

namespace Engine {

double normalizaAngulo(double angulo);

struct PropriedadesMaterial {
    double E;
    double A;
    double I;
};

struct CargaDistribuida {
    double qx1, qx2; // Carga axial (local x) no nó 1 e 2
    double qy1, qy2; // Carga transversal (local y) no nó 1 e 2
};

struct EsforcosLocais {
    double N1; // Força normal no nó 1
    double N2; // Força normal no nó 2
    double V1; // Força cortante no nó 1
    double V2; // Força cortante no nó 2
    double M1; // Momento fletor no nó 1
    double M2; // Momento fletor no nó 2
};

struct Resultado {
    Eigen::VectorXd u;
    Eigen::VectorXd F;
    Eigen::VectorXd reacoes;
    double FatorCarga;
};

} // namespace Engine

#endif // ENGINE_COMMON_H
