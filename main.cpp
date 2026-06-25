#include <iostream>
#include <vector>
#include <map>
#include <memory>
#include <cmath>
#include <algorithm>
#include <fstream>
#include <cstdio>

#if defined(PLATFORM_WEB)
#include <emscripten/emscripten.h>
#else
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif
#endif

#include "Common.h"
#include "No.h"
#include "ElementoFinito.h"
#include "Estrutura.h"
#include "Solvers.h"

#include "analysis/AnalysisWorkerProtocol.h"

using namespace Engine;

namespace
{
    std::ofstream logFile;
    void Log(const std::string& message)
    {
#if defined(PLATFORM_WEB)
        printf("[Worker] %s\n", message.c_str());
#endif
        if (logFile.is_open())
        {
            logFile << message << std::endl;
        }
    }

#if defined(PLATFORM_WEB)
    void PostErrorToParent(const char* message)
    {
        EM_ASM({
            postMessage({ type: "error", message: UTF8ToString($0) });
        }, message);
    }

    bool PostFrameToParent(
        AnalysisWorkerProtocol::MessageType type,
        const std::vector<std::uint8_t>& payload)
    {
        const std::vector<std::uint8_t> frame = AnalysisWorkerProtocol::BuildFrame(type, payload);
        EM_ASM({
            const bytes = HEAPU8.slice($0, $0 + $1);
            postMessage({ type: "frame", bytes: bytes.buffer }, [bytes.buffer]);
        }, frame.data(), static_cast<int>(frame.size()));
        return true;
    }
#else
    void SetBinaryMode()
    {
    #ifdef _WIN32
        _setmode(_fileno(stdin), _O_BINARY);
        _setmode(_fileno(stdout), _O_BINARY);
    #endif
    }

    std::vector<std::uint8_t> ReadAllStdin()
    {
        std::vector<std::uint8_t> buffer;
        std::uint8_t chunk[4096];
        while (std::cin.read(reinterpret_cast<char*>(chunk), sizeof(chunk)) || std::cin.gcount() > 0)
        {
            buffer.insert(buffer.end(), chunk, chunk + std::cin.gcount());
        }
        return buffer;
    }

    bool WriteFrame(
        std::ostream& output,
        AnalysisWorkerProtocol::MessageType type,
        const std::vector<std::uint8_t>& payload)
    {
        const std::vector<std::uint8_t> frame = AnalysisWorkerProtocol::BuildFrame(type, payload);
        output.write(reinterpret_cast<const char*>(frame.data()), static_cast<std::streamsize>(frame.size()));
        output.flush();
        return output.good();
    }
#endif

    int ExecuteJobFromPayload(const std::vector<std::uint8_t>& requestPayload)
    {
        Log("Executing job from payload...");
        ProjectDocument doc;
        AnalysisOptions options;
        if (!AnalysisWorkerProtocol::ParseJobRequestPayload(requestPayload, doc, options))
        {
            Log("Error: Failed to parse payload.");
#if defined(PLATFORM_WEB)
            PostErrorToParent("Failed to parse analysis job payload.");
#endif
            return 1;
        }

        Log("Setup model...");
        // 1. Setup Model
        Estrutura est;
        std::map<int, std::shared_ptr<No>> nodeMap;
        std::map<int, PropriedadesMaterial> matMap;
        std::map<int, std::pair<double, double>> secMap; // area, inertia

        // Materials
        for (const auto& m : doc.materials) {
            PropriedadesMaterial prop;
            prop.E = m.youngModulus;
            prop.A = 0; // Filled by section
            prop.I = 0; // Filled by section
            matMap[m.id] = prop;
        }

        // Sections
        for (const auto& s : doc.sections) {
            secMap[s.id] = { s.area, s.inertia };
        }

        // Nodes
        for (const auto& n : doc.nodes) {
            int id = n.id;
            double x = n.position.x;
            double y = n.position.y;
            // O protocolo já inverteu o Y para nós (UI DOWN -> Engine UP)
            std::vector<int> gdls = { (int)est.Nos.size() * 3, (int)est.Nos.size() * 3 + 1, (int)est.Nos.size() * 3 + 2 };
            auto no = std::make_shared<No>(id, x, y, gdls);
            est.adicionarNo(no);
            nodeMap[id] = no;

            // Boundary conditions
            if (n.support == SupportType::RestrainedX || n.support == SupportType::RestrainedXY || n.support == SupportType::Fixed)
                est.NosFixos.push_back(gdls[0]);
            if (n.support == SupportType::RestrainedY || n.support == SupportType::RestrainedXY || n.support == SupportType::Fixed)
                est.NosFixos.push_back(gdls[1]);
            if (n.support == SupportType::Fixed)
                est.NosFixos.push_back(gdls[2]);
        }

        // Initialize Global Force Vector
        est.ForcasExternas = Eigen::VectorXd::Zero(est.NumGDLs);

        // Nodal Loads
        for (const auto& n : doc.nodes) {
            auto no = nodeMap[n.id];
            est.ForcasExternas(no->gdlGlobais[0]) += n.load.fx;
            est.ForcasExternas(no->gdlGlobais[1]) += n.load.fy;
            est.ForcasExternas(no->gdlGlobais[2]) += n.load.mz;
        }

        // Beams
        std::map<int, std::shared_ptr<ElementoFinito>> beamMap;
        for (const auto& b : doc.beams) {
            int id = b.id;
            int n1 = b.startNodeId;
            int n2 = b.endNodeId;
            int matId = b.materialId;
            int sectionId = b.sectionId;

            PropriedadesMaterial prop = matMap[matId];
            prop.A = secMap[sectionId].first;
            prop.I = secMap[sectionId].second;

            std::shared_ptr<ElementoFinito> viga;
            if (options.type == ::AnalysisType::NonLinearStaticNR ||
                options.type == ::AnalysisType::NonLinearStaticArcLength) {
                viga = std::make_shared<Viga2DCorrotacional>(nodeMap[n1], nodeMap[n2], prop);
            } else {
                viga = std::make_shared<Viga2DLinear>(nodeMap[n1], nodeMap[n2], prop);
            }
            est.adicionarElemento(viga);
            beamMap[id] = viga;
        }

        // Distributed Loads
        for (const auto& dl : doc.distributedLoads) {
            int beamId = dl.beamId;
            if (beamMap.count(beamId)) {
                beamMap[beamId]->setCargaDistribuidaGlobal(
                    dl.value.qxStart, dl.value.qyStart,
                    dl.value.qxEnd, dl.value.qyEnd);
            }
        }

        // Progress Callback
        ProgressCallback onProgress = [](const std::string& label, float progress) {
            AnalysisWorkerProtocol::ProgressUpdateMessage msg;
            msg.label = label;
            msg.progress = progress;
            auto payload = AnalysisWorkerProtocol::BuildProgressUpdatePayload(msg);
#if defined(PLATFORM_WEB)
            PostFrameToParent(AnalysisWorkerProtocol::MessageType::ProgressUpdate, payload);
#else
            WriteFrame(std::cout, AnalysisWorkerProtocol::MessageType::ProgressUpdate, payload);
#endif
        };

        // 2. Solve
        Log("Solving structure...");
        ::AnalysisType type = static_cast<::AnalysisType>(options.type);
        int numSteps = options.numSteps;
        int maxIter = options.maxIter;
        double tolerance = options.tolerance;

        std::vector<AnalysisResult> history;

        if (type == ::AnalysisType::Buckling) {
            auto modos = AnaliseBuckling::executar(est, options.numSteps, onProgress);
            if (modos.empty()) {
                Log("Error: Solver returned empty results for buckling.");
#if defined(PLATFORM_WEB)
                PostFrameToParent(AnalysisWorkerProtocol::MessageType::JobFailed, {});
#else
                WriteFrame(std::cout, AnalysisWorkerProtocol::MessageType::JobFailed, {});
#endif
                return 0;
            }

            for (const auto& modo : modos) {
                AnalysisResult stepRes;
                stepRes.loadFactor = modo.lambda;

                for (const auto& pair : nodeMap) {
                    int id = pair.first;
                    auto no = pair.second;
                    NodeResult nr;
                    nr.nodeId = id;
                    nr.dx = modo.modo(no->gdlGlobais[0]);
                    nr.dy = modo.modo(no->gdlGlobais[1]);
                    nr.rz = modo.modo(no->gdlGlobais[2]);
                    nr.fx = 0.0;
                    nr.fy = 0.0;
                    nr.mz = 0.0;
                    stepRes.nodeResults[id] = nr;
                }
                history.push_back(std::move(stepRes));
            }
        } else {
            std::vector<Resultado> engineResultados;
            if (type == ::AnalysisType::NonLinearStaticNR) {
                AnaliseNaoLinearNR solver(numSteps, maxIter, tolerance);
                engineResultados = solver.executar(est, onProgress);
            } else if (type == ::AnalysisType::NonLinearStaticArcLength) {
                AnaliseNaoLinearCompArco solver(numSteps, maxIter, tolerance);
                engineResultados = solver.executar(est, onProgress);
            } else {
                AnaliseLinear solver;
                engineResultados = solver.executar(est, onProgress);
            }

            if (engineResultados.empty()) {
                Log("Error: Solver returned empty results.");
#if defined(PLATFORM_WEB)
                PostFrameToParent(AnalysisWorkerProtocol::MessageType::JobFailed, {});
#else
                WriteFrame(std::cout, AnalysisWorkerProtocol::MessageType::JobFailed, {});
#endif
                return 0;
            }

            Log("Conversion and send results...");
            // 3. Convert Results
            for (const auto& res : engineResultados) {
                AnalysisResult stepRes;
                stepRes.loadFactor = res.FatorCarga;

                for (const auto& pair : nodeMap) {
                    int id = pair.first;
                    auto no = pair.second;
                    NodeResult nr;
                    nr.nodeId = id;
                    nr.dx = res.u(no->gdlGlobais[0]);
                    nr.dy = res.u(no->gdlGlobais[1]);
                    nr.rz = res.u(no->gdlGlobais[2]);
                    nr.fx = res.reacoes(no->gdlGlobais[0]);
                    nr.fy = res.reacoes(no->gdlGlobais[1]);
                    nr.mz = res.reacoes(no->gdlGlobais[2]);
                    stepRes.nodeResults[id] = nr;
                }

                for (const auto& pair : beamMap) {
                    int id = pair.first;
                    auto elem = pair.second;
                    EsforcosLocais esf = elem->getEsforcosLocais(res.u, res.FatorCarga);
                    
                    BeamResult br;
                    br.beamId = id;
                    br.axialStart = esf.N1;
                    br.axialEnd = esf.N2;
                    br.shearStart = esf.V1;
                    br.shearEnd = esf.V2;
                    br.momentStart = esf.M1;
                    br.momentEnd = esf.M2;
                    stepRes.beamResults[id] = br;

                    stepRes.maxMoment = std::max({stepRes.maxMoment, std::abs(esf.M1), std::abs(esf.M2)});
                    stepRes.maxShear = std::max({stepRes.maxShear, std::abs(esf.V1), std::abs(esf.V2)});
                    stepRes.maxAxial = std::max({stepRes.maxAxial, std::abs(esf.N1), std::abs(esf.N2)});
                }

                for (int i = 0; i < res.u.size(); ++i) {
                    if (i % 3 != 2) {
                        stepRes.maxDisplacement = std::max(stepRes.maxDisplacement, std::abs(res.u(i)));
                    }
                }
                history.push_back(std::move(stepRes));
            }
        }

        const std::vector<std::uint8_t> payloadOut = AnalysisWorkerProtocol::BuildJobSucceededPayload(history);
        Log("Sending JobSucceeded frame. Payload size: " + std::to_string(payloadOut.size()));
#if defined(PLATFORM_WEB)
        PostFrameToParent(AnalysisWorkerProtocol::MessageType::JobSucceeded, payloadOut);
#else
        WriteFrame(std::cout, AnalysisWorkerProtocol::MessageType::JobSucceeded, payloadOut);
#endif
        return 0;
    }

#if defined(PLATFORM_WEB)
    extern "C"
    {
        EMSCRIPTEN_KEEPALIVE void AnalysisWorker_HandleFrame(const std::uint8_t* bytes, int size)
        {
            if (bytes == nullptr || size <= 0) return;

            std::vector<std::uint8_t> frame(bytes, bytes + size);
            AnalysisWorkerProtocol::MessageType requestType{};
            std::vector<std::uint8_t> requestPayload;
            if (!AnalysisWorkerProtocol::TryConsumeFrame(frame, requestType, requestPayload) ||
                requestType != AnalysisWorkerProtocol::MessageType::JobRequest)
            {
                PostErrorToParent("Invalid analysis job frame received.");
                EM_ASM({ postMessage({ type: "done" }); close(); });
                return;
            }

            ExecuteJobFromPayload(requestPayload);
            EM_ASM({ postMessage({ type: "done" }); close(); });
        }
    }
#endif
}

int main()
{
    logFile.open("worker_log.txt", std::ios::app);
    Log("\n--- Worker Started ---");
#if defined(PLATFORM_WEB)
    emscripten_exit_with_live_runtime();
    return 0;
#else
    SetBinaryMode();

    Log("Reading stdin...");
    std::vector<std::uint8_t> buffer = ReadAllStdin();
    Log("Read " + std::to_string(buffer.size()) + " bytes from stdin.");
    if (buffer.empty()) 
    {
        Log("Error: stdin buffer empty.");
        return 0;
    }

    AnalysisWorkerProtocol::MessageType type;
    std::vector<std::uint8_t> payload;
    if (!AnalysisWorkerProtocol::TryConsumeFrame(buffer, type, payload) || 
        type != AnalysisWorkerProtocol::MessageType::JobRequest)
    {
        Log("Error: Invalid frame or not a JobRequest.");
        return 1;
    }

    return ExecuteJobFromPayload(payload);
#endif
}
