#include "Solvers.h"
#include <Eigen/Eigenvalues>
#include <Eigen/SparseLU>
#include <Eigen/SparseCholesky>
#include <algorithm>
#include <random>
#include <cstdio>
#include <iostream>

// For logging that works both in main app and worker
#if defined(PLATFORM_DESKTOP) && !defined(ANALYSIS_WORKER)
#include <raylib.h>
#define ENGINE_LOG(msg) TraceLog(LOG_INFO, msg)
#define ENGINE_LOG_ERROR(msg) TraceLog(LOG_ERROR, msg)
#else
#define ENGINE_LOG(msg) std::cerr << "[Engine] " << msg << std::endl
#define ENGINE_LOG_ERROR(msg) std::cerr << "[Engine Error] " << msg << std::endl
#endif

namespace Engine {

// --- ANALISE BUCKLING ---

std::vector<AnaliseBuckling::ModoBuckling> AnaliseBuckling::executar(Estrutura& est, int numModos, ProgressCallback onProgress) {
    if (onProgress) onProgress("Calculando esforços de referência...", 0.1f);
    
    // 1. Solve preliminary linear analysis to get internal member forces (N)
    Eigen::VectorXd uZero = Eigen::VectorXd::Zero(est.NumGDLs);
    Eigen::SparseMatrix<double> K_global = Construtor::montarMatrizRigidezGlobal(est, uZero);
    Eigen::VectorXd F_ref = Construtor::montarVetorForcasReferencia(est);
    
    Eigen::SparseMatrix<double> K_sys = K_global;
    Eigen::VectorXd F_sys = F_ref;
    est.aplicarCondicoesContorno(K_sys, F_sys);
    
    Eigen::SparseLU<Eigen::SparseMatrix<double>> solver;
    solver.compute(K_sys);
    if (solver.info() != Eigen::Success) {
        ENGINE_LOG_ERROR("Buckling: Falha ao decompor matriz de rigidez.");
        return {};
    }
    Eigen::VectorXd u_ref = solver.solve(F_sys);

    // 2. Build Geometric Stiffness Matrix KG using internal forces from u_ref
    if (onProgress) onProgress("Montando matriz geométrica...", 0.3f);
    
    Eigen::VectorXd esforcosNormais = Eigen::VectorXd::Zero(est.Elementos.size());
    double totalN = 0.0;
    for (size_t i = 0; i < est.Elementos.size(); ++i) {
        EsforcosLocais esf = est.Elementos[i]->getEsforcosLocais(u_ref, 1.0);
        double Navg = (esf.N1 + esf.N2) * 0.5;
        esforcosNormais(i) = Navg; 
        totalN += std::abs(Navg);
    }
    
    if (totalN < 1e-9) {
        ENGINE_LOG_ERROR("Buckling: Esforços axiais nulos. Verifique as cargas aplicadas.");
        return {};
    }

    Eigen::SparseMatrix<double> KG = Construtor::montarMatrizRigidezGeometricaGlobal(est, esforcosNormais);

    // 3. Setup Generalized Eigenvalue Problem: K*phi = lambda*(-KG)*phi
    // We solve (-KG)*phi = mu*K*phi, where mu = 1/lambda
    
    // GDLs livres indices
    std::vector<bool> isFixed(est.NumGDLs, false);
    for (int GDL : est.NosFixos) isFixed[GDL] = true;
    
    std::vector<int> livres;
    for (int i = 0; i < est.NumGDLs; ++i) {
        if (!isFixed[i]) livres.push_back(i);
    }
    int nf = (int)livres.size();
    if (nf == 0) return {};

    std::vector<int> globalToFree(est.NumGDLs, -1);
    for (int i = 0; i < nf; ++i) globalToFree[livres[i]] = i;

    auto extrairSubmatrizEsparsa = [&](const Eigen::SparseMatrix<double>& M) {
        std::vector<Eigen::Triplet<double>> triplets;
        for (int k = 0; k < M.outerSize(); ++k) {
            for (Eigen::SparseMatrix<double>::InnerIterator it(M, k); it; ++it) {
                int rFree = globalToFree[it.row()];
                int cFree = globalToFree[it.col()];
                if (rFree != -1 && cFree != -1) {
                    triplets.push_back({rFree, cFree, it.value()});
                }
            }
        }
        Eigen::SparseMatrix<double> Mff(nf, nf);
        Mff.setFromTriplets(triplets.begin(), triplets.end());
        return Mff;
    };

    Eigen::SparseMatrix<double> Kff = extrairSubmatrizEsparsa(K_global);
    Eigen::SparseMatrix<double> KGff = extrairSubmatrizEsparsa(KG);
    Eigen::SparseMatrix<double> negKGff = -KGff;

    std::vector<ModoBuckling> modos;

    if (nf < 800) {
        if (onProgress) onProgress("Resolvendo autovalores (Denso)...", 0.6f);
        Eigen::MatrixXd K_d = Eigen::MatrixXd(Kff);
        Eigen::MatrixXd negKG_d = Eigen::MatrixXd(negKGff);

        Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> ges;
        ges.compute(negKG_d, K_d);

        if (ges.info() == Eigen::Success) {
            for (int i = ges.eigenvalues().size() - 1; i >= 0; --i) {
                double mu = ges.eigenvalues()(i);
                if (mu > 1e-12) {
                    double lambda = 1.0 / mu;
                    Eigen::VectorXd modoF = ges.eigenvectors().col(i);
                    Eigen::VectorXd modoG = Eigen::VectorXd::Zero(est.NumGDLs);
                    for (int j = 0; j < nf; ++j) modoG(livres[j]) = modoF(j);
                    
                    double maxTransl = 0.0;
                    for (const auto& no : est.Nos) {
                        double dx = modoG(no->gdlGlobais[0]);
                        double dy = modoG(no->gdlGlobais[1]);
                        maxTransl = std::max(maxTransl, std::sqrt(dx * dx + dy * dy));
                    }
                    if (maxTransl > 1e-15) modoG /= maxTransl;
                    modos.push_back({modoG, lambda});
                }
            }
        }
    } else {
        if (onProgress) onProgress("Resolvendo autovalores (Subespaço)...", 0.5f);
        int m = std::min(nf, numModos * 2 + 10);
        Eigen::MatrixXd V = Eigen::MatrixXd::Random(nf, m);
        
        Eigen::SparseLU<Eigen::SparseMatrix<double>> K_solver;
        K_solver.compute(Kff);
        if (K_solver.info() == Eigen::Success) {
            for (int iter = 0; iter < 20; iter++) {
                Eigen::MatrixXd V_new = K_solver.solve(negKGff * V);
                Eigen::MatrixXd Kr = V_new.transpose() * Kff * V_new;
                Eigen::MatrixXd KGr = V_new.transpose() * negKGff * V_new;
                Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> ges(KGr, Kr);
                if (ges.info() != Eigen::Success) break;
                V = V_new * ges.eigenvectors();
            }

            Eigen::MatrixXd finalKr = V.transpose() * Kff * V;
            Eigen::MatrixXd finalKGr = V.transpose() * negKGff * V;
            Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> finalGes(finalKGr, finalKr);
            
            if (finalGes.info() == Eigen::Success) {
                for (int i = m - 1; i >= 0; i--) {
                    double mu = finalGes.eigenvalues()(i);
                    if (mu > 1e-12) {
                        double lambda = 1.0 / mu;
                        Eigen::VectorXd modoF = V * finalGes.eigenvectors().col(i);
                        Eigen::VectorXd modoG = Eigen::VectorXd::Zero(est.NumGDLs);
                        for (int j = 0; j < nf; j++) modoG(livres[j]) = modoF(j);
                        double maxT = 0.0;
                        for (const auto& no : est.Nos) {
                            maxT = std::max(maxT, std::sqrt(modoG(no->gdlGlobais[0])*modoG(no->gdlGlobais[0]) + modoG(no->gdlGlobais[1])*modoG(no->gdlGlobais[1])));
                        }
                        if (maxT > 1e-15) modoG /= maxT;
                        modos.push_back({modoG, lambda});
                    }
                }
            }
        }
    }

    // Sort by lambda ascending (smallest positive first)
    std::sort(modos.begin(), modos.end(), [](const ModoBuckling& a, const ModoBuckling& b) {
        return a.lambda < b.lambda;
    });

    if (numModos > 0 && modos.size() > (size_t)numModos) {
        modos.resize(numModos);
    }

    if (onProgress) onProgress("Concluído", 1.0f);
    return modos;
}

// --- ANALISE LINEAR ---

std::vector<Resultado> AnaliseLinear::executar(Estrutura& est, ProgressCallback onProgress) {
    if (onProgress) onProgress("Montando sistema linear...", 0.2f);
    Eigen::VectorXd uZero = Eigen::VectorXd::Zero(est.NumGDLs);
    Eigen::SparseMatrix<double> K = Construtor::montarMatrizRigidezGlobal(est, uZero);
    Eigen::VectorXd F = Construtor::montarVetorForcasReferencia(est);

    Eigen::SparseMatrix<double> K_sys = K;
    Eigen::VectorXd F_sys = F;
    est.aplicarCondicoesContorno(K_sys, F_sys);

    if (onProgress) onProgress("Resolvendo sistema (LU)...", 0.5f);
    Eigen::SparseLU<Eigen::SparseMatrix<double>> solver;
    solver.compute(K_sys);
    if (solver.info() != Eigen::Success) {
        ENGINE_LOG_ERROR("Linear: Falha ao decompor matriz de rigidez.");
        return {};
    }
    Eigen::VectorXd u = solver.solve(F_sys);

    if (onProgress) onProgress("Calculando reações...", 0.8f);
    Eigen::VectorXd reacoes = K * u - F;
    
    Resultado res;
    res.u = u;
    res.F = F;
    res.reacoes = reacoes;
    res.FatorCarga = 1.0;
    
    if (onProgress) onProgress("Concluído", 1.0f);
    return {res};
}

// --- ANALISE NAO LINEAR (NEWTON-RAPHSON) ---

AnaliseNaoLinearNR::AnaliseNaoLinearNR(int passos, int iteracoes, double tolerancia)
    : numPassos(passos), maxIter(iteracoes), tol(tolerancia) {}

std::vector<Resultado> AnaliseNaoLinearNR::executar(Estrutura& est, ProgressCallback onProgress) {
    Eigen::VectorXd uAtual = Eigen::VectorXd::Zero(est.NumGDLs);
    Eigen::VectorXd FRef = Construtor::montarVetorForcasReferencia(est);
    std::vector<Resultado> historico;

    double current_tol = std::max(tol, tol * FRef.norm());

    // Estado inicial (passo 0)
    Resultado res0;
    res0.u = Eigen::VectorXd::Zero(est.NumGDLs);
    res0.F = Eigen::VectorXd::Zero(est.NumGDLs);
    res0.reacoes = Eigen::VectorXd::Zero(est.NumGDLs);
    res0.FatorCarga = 0.0;
    historico.push_back(res0);

    for (int passo = 1; passo <= numPassos; passo++) {
        double lambda = (double)passo / numPassos;
        if (onProgress) {
            char buf[64];
            std::sprintf(buf, "Passo N-R %d/%d (lambda=%.2f)", passo, numPassos, lambda);
            onProgress(buf, (float)passo / numPassos);
        }

        for (int iter = 0; iter < maxIter; iter++) {
            Eigen::SparseMatrix<double> KT = Construtor::montarMatrizRigidezGlobal(est, uAtual);
            Eigen::VectorXd Fint = Construtor::montarForcasInternasGlobais(est, uAtual);
            Eigen::VectorXd R = (lambda * FRef) - Fint;

            // CORRECAO: o residuo nos GDLs restritos equivale a reacao de apoio (nao-nulo por
            // definicao) e nao deve ser comparado a tolerancia absoluta do criterio de parada.
            Eigen::VectorXd R_check = R;
            for (int gdl : est.NosFixos) R_check(gdl) = 0.0;
            if (R_check.norm() < current_tol) break;

            Eigen::SparseMatrix<double> KT_sys = KT;
            Eigen::VectorXd R_sys = R;
            est.aplicarCondicoesContorno(KT_sys, R_sys);

            Eigen::SparseLU<Eigen::SparseMatrix<double>> solver;
            solver.compute(KT_sys);
            if (solver.info() != Eigen::Success) {
                ENGINE_LOG_ERROR("N-R: Falha ao decompor matriz tangente.");
                return historico;
            }
            Eigen::VectorXd du = solver.solve(R_sys);
            uAtual += du;
        }
        
        Resultado res;
        res.u = uAtual;
        res.F = lambda * FRef;
        // Reações aproximadas
        res.reacoes = Construtor::montarForcasInternasGlobais(est, uAtual) - (lambda * FRef);
        res.FatorCarga = lambda;
        historico.push_back(res);
    }
    return historico;
}

// --- ANALISE NAO LINEAR (COMPRIMENTO DE ARCO) ---

AnaliseNaoLinearCompArco::AnaliseNaoLinearCompArco(int passos, int iteracoes, double tolerancia, double comprimentoArcoInicial, double iterDesejadas)
    : numPassos(passos), maxIter(iteracoes), tol(tolerancia), deltal0(comprimentoArcoInicial), Nd(iterDesejadas) {}

std::vector<Resultado> AnaliseNaoLinearCompArco::executar(Estrutura& est, ProgressCallback onProgress) {
    Eigen::VectorXd u = Eigen::VectorXd::Zero(est.NumGDLs);
    Eigen::VectorXd FRef = Construtor::montarVetorForcasReferencia(est);
    
    // Calibração Inteligente do Comprimento de Arco Inicial (dl)
    // Queremos que o primeiro passo seja aproximadamente 5% da carga total (lambda = 0.05)
    double target_dlambda = 0.05;
    
    Eigen::SparseMatrix<double> K0 = Construtor::montarMatrizRigidezGlobal(est, u);
    Eigen::SparseMatrix<double> K0_sys = K0;
    Eigen::VectorXd FRef_sys = FRef;
    est.aplicarCondicoesContorno(K0_sys, FRef_sys);
    
    Eigen::SparseLU<Eigen::SparseMatrix<double>> solver0;
    solver0.compute(K0_sys);
    if (solver0.info() == Eigen::Success) {
        Eigen::VectorXd u0 = solver0.solve(FRef_sys);
        // dl = dlambda * sqrt(u0^T * u0 + 1)
        double dl_auto = target_dlambda * std::sqrt(u0.dot(u0) + 1.0);
        deltal0 = dl_auto; // Atualiza a referência base para os limites de ajuste
    }
    
    double lambda = 0.0;
    double dl = deltal0; 
    
    std::vector<Resultado> historico;

    // Estado inicial (passo 0)
    Resultado res0;
    res0.u = Eigen::VectorXd::Zero(est.NumGDLs);
    res0.F = Eigen::VectorXd::Zero(est.NumGDLs);
    res0.reacoes = Eigen::VectorXd::Zero(est.NumGDLs);
    res0.FatorCarga = 0.0;
    historico.push_back(res0);

    Eigen::VectorXd du_prev = Eigen::VectorXd::Zero(est.NumGDLs);
    double dlambda_prev = 0.0;

    int totalPassos = (numPassos > 0) ? numPassos : 50;

    for (int passo = 1; passo <= totalPassos; passo++) {
        if (onProgress) {
            char buf[64];
            std::sprintf(buf, "Passo Comp. Arco %d/%d (lambda=%.2f)", passo, totalPassos, lambda);
            onProgress(buf, (float)passo / totalPassos);
        }

        // 1. Predictor
        Eigen::SparseMatrix<double> KT = Construtor::montarMatrizRigidezGlobal(est, u);
        Eigen::SparseMatrix<double> KT_sys = KT;
        Eigen::VectorXd FRef_sys = FRef;
        est.aplicarCondicoesContorno(KT_sys, FRef_sys);

        Eigen::SparseLU<Eigen::SparseMatrix<double>> solver;
        solver.compute(KT_sys);
        if (solver.info() != Eigen::Success) return historico;

        Eigen::VectorXd du_bar = solver.solve(FRef_sys);
        
        double dlambda = dl / std::sqrt(du_bar.dot(du_bar) + 1.0);
        
        // Direção do passo
        if (passo > 1) {
            if (du_prev.dot(dlambda * du_bar) + dlambda_prev * dlambda < 0) dlambda = -dlambda;
        }

        u += dlambda * du_bar;
        lambda += dlambda;

        // 2. Corrector
        int iters = 0;
        double current_tol = std::max(tol, tol * FRef.norm());
        for (int iter = 0; iter < maxIter; iter++) {
            iters++;
            KT = Construtor::montarMatrizRigidezGlobal(est, u);
            Eigen::VectorXd Fint = Construtor::montarForcasInternasGlobais(est, u);
            Eigen::VectorXd R = (lambda * FRef) - Fint;

            // CORRECAO: mesma correcao aplicada ao residuo de convergencia (ver AnaliseNaoLinearNR)
            Eigen::VectorXd R_check = R;
            for (int gdl : est.NosFixos) R_check(gdl) = 0.0;
            if (R_check.norm() < current_tol) break;

            KT_sys = KT;
            Eigen::VectorXd R_sys = R;
            est.aplicarCondicoesContorno(KT_sys, R_sys);
            
            solver.compute(KT_sys);
            Eigen::VectorXd du_R = solver.solve(R_sys);
            
            FRef_sys = FRef;
            est.aplicarCondicoesContorno(KT_sys, FRef_sys);
            Eigen::VectorXd du_F = solver.solve(FRef_sys);

            // Constrain linear: du_bar^T * du_iter + dlambda_iter = 0
            double d_lambda = -(du_bar.dot(du_R)) / (du_bar.dot(du_F) + 1.0);
            
            u += du_R + d_lambda * du_F;
            lambda += d_lambda;
        }

        du_prev = dlambda * du_bar; // Simplificado para o próximo preditor
        dlambda_prev = dlambda;

        // Adjust dl
        if (iters > 0) dl *= std::sqrt(Nd / iters);
        if (dl > deltal0 * 5.0) dl = deltal0 * 5.0;
        if (dl < deltal0 / 5.0) dl = deltal0 / 5.0;

        Resultado res;
        res.u = u;
        res.F = lambda * FRef;
        res.reacoes = Construtor::montarForcasInternasGlobais(est, u) - (lambda * FRef);
        res.FatorCarga = lambda;
        historico.push_back(res);

        if (passo >= totalPassos) break;
    }
    return historico;
}

} // namespace Engine
