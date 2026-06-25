#ifndef ENGINE_ELEMENTOFINITO_H
#define ENGINE_ELEMENTOFINITO_H

#include <memory>
#include <vector>
#include "Common.h"
#include "No.h"

namespace Engine {

class ElementoFinito {
public:
    CargaDistribuida carga = {0.0, 0.0};
    virtual ~ElementoFinito() = default;
    virtual std::vector<int> getGDLsGlobais() const = 0;
    virtual Eigen::MatrixXd getMatrizRigidezGlobal(const Eigen::VectorXd& uGlobal) const = 0;
    virtual Eigen::VectorXd getForcasInternasGlobais(const Eigen::VectorXd& uGlobal) const = 0;
    virtual EsforcosLocais getEsforcosLocais(const Eigen::VectorXd& uGlobal, double lambda = 1.0) const = 0;
    virtual Eigen::MatrixXd getMatrizRigidezGeometrica(double N) const = 0;
    virtual Eigen::VectorXd getForcasEquivalentes() const = 0;
    virtual void atualizarGeometria() = 0;
    void setCargaDistribuida(double qx1, double qy1, double qx2, double qy2) { carga = {qx1, qy1, qx2, qy2}; }
    virtual void setCargaDistribuidaGlobal(double Qx1, double Qy1, double Qx2, double Qy2) = 0;
};

class Viga2DLinear : public ElementoFinito {
private:
    std::shared_ptr<No> n1, n2;
    PropriedadesMaterial material;
    double Linicial, cosInicial, senInicial;

public:
    Viga2DLinear(std::shared_ptr<No> n1, std::shared_ptr<No> n2, PropriedadesMaterial material);
    void atualizarGeometria() override;
    void setCargaDistribuidaGlobal(double Qx1, double Qy1, double Qx2, double Qy2) override;
    std::vector<int> getGDLsGlobais() const override;
    Eigen::MatrixXd getMatrizRigidezGlobal(const Eigen::VectorXd& uGlobal) const override;
    Eigen::VectorXd getForcasInternasGlobais(const Eigen::VectorXd& uGlobal) const override;
    EsforcosLocais getEsforcosLocais(const Eigen::VectorXd& uGlobal, double lambda = 1.0) const override;
    Eigen::MatrixXd getMatrizRigidezGeometrica(double N) const override;
    Eigen::VectorXd getForcasEquivalentes() const override;

private:
    Eigen::MatrixXd calcularkLocal() const;
    Eigen::MatrixXd calcularTransformacao() const;
};

class Viga2DCorrotacional : public ElementoFinito {
private:
    std::shared_ptr<No> n1, n2;
    PropriedadesMaterial mat;
    double L0;

public:
    Viga2DCorrotacional(std::shared_ptr<No> no1, std::shared_ptr<No> no2, PropriedadesMaterial m);
    void atualizarGeometria() override;
    void setCargaDistribuidaGlobal(double Qx1, double Qy1, double Qx2, double Qy2) override;
    std::vector<int> getGDLsGlobais() const override;
    Eigen::MatrixXd getMatrizRigidezGlobal(const Eigen::VectorXd& uGlobal) const override;
    Eigen::VectorXd getForcasInternasGlobais(const Eigen::VectorXd& uGlobal) const override;
    EsforcosLocais getEsforcosLocais(const Eigen::VectorXd& uGlobal, double lambda = 1.0) const override;
    Eigen::MatrixXd getMatrizRigidezGeometrica(double N) const override;
    Eigen::VectorXd getForcasEquivalentes() const override;
};

} // namespace Engine

#endif // ENGINE_ELEMENTOFINITO_H
