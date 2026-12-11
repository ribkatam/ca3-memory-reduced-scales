// CA3 spiking network in CARLsim 6: network construction, resting run, training,
// full- and partial-cue tests, spike and voltage output.
// Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).

#include <carlsim.h>
#include <random>
#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <algorithm>
#include <numeric>
#include <cctype>
#include <cstdlib>
#include <map>
#include <array>
#include <sstream>
#include <sys/types.h>
#include <sys/stat.h>
#include <unistd.h>
#include <sys/wait.h>

using namespace std;

struct ConnectionSTP {
    float u;
    float tau_u;
    float tau_x;
    float td_ampa;
    float td_gabaa;
};

struct ConnectionParams {
    float w_init;
    float w_max;
    float prob;
    float g;
    bool plastic;
};

struct IzhParams {
    float C;
    float k;
    float vr;
    float vt;
    float a;
    float b;
    float vpeak;
    float c;
    float d;
    int refractory;
};

struct SimConfig {
    int numGPUs;
    int randSeed;
    std::string trialFolder;
    std::string datFolder;
    float injectedCurrent;
    int stimDuration;
    int interStimInterval;
    int initSettleDuration;
    int patternSettleDuration;
    int memoryStartupNeurons;
    int memoryStartupStride;
    int memoryStartupDurationMs;
    float memoryStartupCurrent;

    std::string optimizationStage;
    int restAnalysisStartMs;
    int restAnalysisEndMs;

    int numPatterns;
    int numSpikes;
    int stepDuration;
    int assemblySize;
    bool saveFigure2Weights;
    float stdpAlpha;
    float stdpTau;

    int n0;
    int n1;
    int n2;
    std::string name0;
    std::string name1;
    std::string name2;
    std::string type0;
    std::string type1;
    std::string type2;
    IzhParams izh0;
    IzhParams izh1;
    IzhParams izh2;

    ConnectionParams conn_00, conn_01, conn_02;
    ConnectionParams conn_10, conn_11, conn_12;
    ConnectionParams conn_20, conn_21, conn_22;

    std::array<int, 3> startupStimNeurons;
    std::array<int, 3> startupStimDurationMs;
    std::array<float, 3> startupStimCurrent;

    float i_g0_base;
    float i_g1_base;
    float i_g2_base;

    ConnectionSTP stp_00, stp_01, stp_02;
    ConnectionSTP stp_10, stp_11, stp_12;
    ConnectionSTP stp_20, stp_21, stp_22;

    bool noisyDrive;
    std::array<float, 3> bgNoiseMu;
    std::array<float, 3> bgNoiseSigma;
    float bgNoiseSigmaPattern0;
};

struct CA3Groups {
    int G0;
    int G1;
    int G2;
};

struct Monitors {
    SpikeMonitor* SM0;
    SpikeMonitor* SM1;
    SpikeMonitor* SM2;

    ConnectionMonitor* CM_00;
    ConnectionMonitor* CM_01;
    ConnectionMonitor* CM_02;

    ConnectionMonitor* CM_10;
    ConnectionMonitor* CM_11;
    ConnectionMonitor* CM_12;

    ConnectionMonitor* CM_20;
    ConnectionMonitor* CM_21;
    ConnectionMonitor* CM_22;

    NeuronMonitor* NM0;
    NeuronMonitor* NM1;
    NeuronMonitor* NM2;
};

struct NeuronGroup {
    int id;
    int range;
    std::vector<float> background_current;
};

struct NoiseDrive {
    bool enabled = false;
    std::array<float, 3> mu = {{0.0f, 0.0f, 0.0f}};
    std::array<float, 3> sigma = {{0.0f, 0.0f, 0.0f}};
    float sigmaPattern0 = 0.0f;
    std::mt19937 rng;
    std::uniform_real_distribution<float> uniform{0.0f, 1.0f};

    void fill(std::vector<float>& current, int group, float base, bool patternWindow) {
        const float s = (group == 0 && patternWindow && sigmaPattern0 > 0.0f)
                            ? sigmaPattern0 : sigma[group];
        if (!enabled || s <= 0.0f) {
            std::fill(current.begin(), current.end(), base);
            return;
        }
        std::lognormal_distribution<float> lognormal(mu[group], s);
        for (float& value : current) {
            value = std::min(base + lognormal(rng) * uniform(rng), 10000.0f);
        }
    }
};

std::string requireStringParam(const std::map<std::string, std::string>& params, const std::string& key) {
    auto it = params.find(key);
    if (it == params.end() || it->second.empty()) {
        cerr << "Required parameter '" << key << "' is missing from config.\n";
        exit(1);
    }
    return it->second;
}

float requireFloatParam(const std::map<std::string, std::string>& params, const std::string& key) {
    return std::stof(requireStringParam(params, key));
}

int requireIntParam(const std::map<std::string, std::string>& params, const std::string& key) {
    return std::stoi(requireStringParam(params, key));
}

bool requireBoolParam(const std::map<std::string, std::string>& params, const std::string& key) {
    std::string value = requireStringParam(params, key);

    if (value == "1") return true;
    if (value == "0") return false;

    cerr << "Error: Invalid boolean value '" << value
         << "' for parameter '" << key << "'. Use exactly 1 or 0.\n";
    exit(1);
}

std::map<std::string, std::string> readConfigFile(const std::string& filename) {
    std::map<std::string, std::string> config;
    std::ifstream is(filename);
    if (!is.is_open()) { cerr << "Error: Could not open config file " << filename << endl; exit(1); }
    std::string line;
    while (std::getline(is, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::stringstream ss(line);
        std::string key, value;
        if (ss >> key >> value) config[key] = value;
    }
    return config;
}

std::string safeFileStem(const std::string& name) {
    std::string out;
    for (char ch : name) {
        unsigned char c = static_cast<unsigned char>(ch);
        if (std::isalnum(c) || ch == '_' || ch == '-') {
            out.push_back(ch);
        } else {
            out.push_back('_');
        }
    }
    return out.empty() ? "group" : out;
}

void ensureDirectory(const std::string& path) {
    if (path.empty()) {
        std::cerr << "Error: Cannot create empty directory path.\n";
        exit(1);
    }

    struct stat st;
    if (stat(path.c_str(), &st) == 0) {
        if (S_ISDIR(st.st_mode)) return;
        std::cerr << "Error: Path exists but is not a directory: " << path << "\n";
        exit(1);
    }

    if (mkdir(path.c_str(), 0775) != 0) {
        std::cerr << "Error: Could not create directory: " << path << "\n";
        exit(1);
    }
}

void saveVectorOfVectors(const std::vector<std::vector<int>>& data, const std::string& filename) {
    std::ofstream outputFile(filename);
    if (!outputFile.is_open()) {
        std::cerr << "Error: Could not open " << filename << " for writing.\n";
        return;
    }

    for (const auto& row : data) {
        for (size_t i = 0; i < row.size(); i++) {
            outputFile << row[i];
            if (i < row.size() - 1) outputFile << " ";
        }
        outputFile << "\n";
    }
}

CA3Groups setupCA3Groups(CARLsim& sim, const SimConfig& cfg) {
    CA3Groups grp;

    auto neuronTypeFromString = [](const std::string& type) {
        if (type == "EXCITATORY_NEURON") return EXCITATORY_NEURON;
        if (type == "INHIBITORY_NEURON") return INHIBITORY_NEURON;

        std::cerr << "Error: Unknown neuron group type '" << type
                  << "'. Use exactly EXCITATORY_NEURON or INHIBITORY_NEURON.\n";
        exit(1);
    };

    grp.G0 = sim.createGroup(cfg.name0, cfg.n0, neuronTypeFromString(cfg.type0), 0, GPU_CORES);
    grp.G1 = sim.createGroup(cfg.name1, cfg.n1, neuronTypeFromString(cfg.type1), 0, GPU_CORES);
    grp.G2 = sim.createGroup(cfg.name2, cfg.n2, neuronTypeFromString(cfg.type2), 0, GPU_CORES);

    auto setIzhParams = [&](int groupId, const IzhParams& izh) {
        sim.setNeuronParameters(groupId,
                                izh.C,     0.0f,
                                izh.k,     0.0f,
                                izh.vr,    0.0f,
                                izh.vt,    0.0f,
                                izh.a,     0.0f,
                                izh.b,     0.0f,
                                izh.vpeak, 0.0f,
                                izh.c,     0.0f,
                                izh.d,     0.0f,
                                izh.refractory);
    };

    setIzhParams(grp.G0, cfg.izh0);
    setIzhParams(grp.G1, cfg.izh1);
    setIzhParams(grp.G2, cfg.izh2);

    return grp;
}

void setupConnections(CARLsim& sim, const CA3Groups& grp, const SimConfig& cfg) {
    auto connectPair = [&](int pre, int post, const ConnectionParams& cp) {
        sim.connect(pre, post, "random",
                    RangeWeight(0.0f, cp.w_init, cp.w_max),
                    cp.prob,
                    RangeDelay(1, 1), RadiusRF(-1.0),
                    cp.plastic ? SYN_PLASTIC : SYN_FIXED,
                    cp.g, 0.0f);
    };

    connectPair(grp.G0, grp.G0, cfg.conn_00);
    connectPair(grp.G0, grp.G1,    cfg.conn_01);
    connectPair(grp.G0, grp.G2, cfg.conn_02);

    connectPair(grp.G1, grp.G0,    cfg.conn_10);
    connectPair(grp.G1, grp.G1,       cfg.conn_11);
    connectPair(grp.G1, grp.G2,    cfg.conn_12);

    connectPair(grp.G2, grp.G0, cfg.conn_20);
    connectPair(grp.G2, grp.G1,    cfg.conn_21);
    connectPair(grp.G2, grp.G2, cfg.conn_22);
}

void setupSTP(CARLsim& sim, const CA3Groups& grp, const SimConfig& cfg) {
    auto applySTP = [&](int pre, int post, const ConnectionSTP& stp) {
        sim.setSTP(pre, post, true,
                   STPu(stp.u, 0.0f),
                   STPtauU(stp.tau_u, 0.0f),
                   STPtauX(stp.tau_x, 0.0f),
                   STPtdAMPA(stp.td_ampa, 0.0f),
                   STPtdNMDA(150.0f, 0.0f),
                   STPtdGABAa(stp.td_gabaa, 0.0f),
                   STPtdGABAb(150.0f, 0.0f),
                   STPtrNMDA(0.0f, 0.0f),
                   STPtrGABAb(0.0f, 0.0f));
    };

    applySTP(grp.G0, grp.G0, cfg.stp_00);
    applySTP(grp.G0, grp.G1,    cfg.stp_01);
    applySTP(grp.G0, grp.G2, cfg.stp_02);

    applySTP(grp.G1, grp.G0, cfg.stp_10);
    applySTP(grp.G1, grp.G1,    cfg.stp_11);
    applySTP(grp.G1, grp.G2, cfg.stp_12);

    applySTP(grp.G2, grp.G0, cfg.stp_20);
    applySTP(grp.G2, grp.G1,    cfg.stp_21);
    applySTP(grp.G2, grp.G2, cfg.stp_22);
}

void setupSTDP(CARLsim& sim, int pre, int post, float stdp_alpha, float stdp_tau) {
    sim.setESTDP(pre, post, true, STANDARD, ExpCurve(stdp_alpha, stdp_tau, stdp_alpha, stdp_tau));
}

void setupConfigMonitors(CARLsim& sim, Monitors& mons, const CA3Groups& grp, const SimConfig& cfg, const string& suffix) {
    const string g0Name = safeFileStem(cfg.name0);
    const string g1Name = safeFileStem(cfg.name1);
    const string g2Name = safeFileStem(cfg.name2);

    mons.SM0 = sim.setSpikeMonitor(grp.G0, cfg.datFolder + "/spike_" + g0Name + suffix + ".dat");
    mons.SM1 = sim.setSpikeMonitor(grp.G1, cfg.datFolder + "/spike_" + g1Name + suffix + ".dat");
    mons.SM2 = sim.setSpikeMonitor(grp.G2, cfg.datFolder + "/spike_" + g2Name + suffix + ".dat");
    mons.NM0 = sim.setNeuronMonitor(grp.G0, cfg.datFolder + "/neuron_" + g0Name + suffix + ".dat");
    mons.NM1 = sim.setNeuronMonitor(grp.G1, cfg.datFolder + "/neuron_" + g1Name + suffix + ".dat");
    mons.NM2 = sim.setNeuronMonitor(grp.G2, cfg.datFolder + "/neuron_" + g2Name + suffix + ".dat");

    const bool persistVoltage = suffix != "_rest";
    mons.NM0->setPersistentData(persistVoltage);
    mons.NM1->setPersistentData(persistVoltage);
    mons.NM2->setPersistentData(persistVoltage);
    mons.SM0->setPersistentData(true);
    mons.SM1->setPersistentData(true);
    mons.SM2->setPersistentData(true);
    mons.SM0->startRecording();
    mons.SM1->startRecording();
    mons.SM2->startRecording();
    mons.NM0->startRecording();
    mons.NM1->startRecording();
    mons.NM2->startRecording();
}

void setupSetupMonitors(CARLsim& sim, Monitors& mons, const CA3Groups& grp, const SimConfig& cfg, const string& suffix) {
    mons.CM_00 = sim.setConnectionMonitor(grp.G0, grp.G0, cfg.datFolder + "/weights_00" + suffix + ".dat");
    mons.CM_01 = sim.setConnectionMonitor(grp.G0, grp.G1, cfg.datFolder + "/weights_01" + suffix + ".dat");
    mons.CM_02 = sim.setConnectionMonitor(grp.G0, grp.G2, cfg.datFolder + "/weights_02" + suffix + ".dat");

    mons.CM_10 = sim.setConnectionMonitor(grp.G1, grp.G0, cfg.datFolder + "/weights_10" + suffix + ".dat");
    mons.CM_11 = sim.setConnectionMonitor(grp.G1, grp.G1, cfg.datFolder + "/weights_11" + suffix + ".dat");
    mons.CM_12 = sim.setConnectionMonitor(grp.G1, grp.G2, cfg.datFolder + "/weights_12" + suffix + ".dat");

    mons.CM_20 = sim.setConnectionMonitor(grp.G2, grp.G0, cfg.datFolder + "/weights_20" + suffix + ".dat");
    mons.CM_21 = sim.setConnectionMonitor(grp.G2, grp.G1, cfg.datFolder + "/weights_21" + suffix + ".dat");
    mons.CM_22 = sim.setConnectionMonitor(grp.G2, grp.G2, cfg.datFolder + "/weights_22" + suffix + ".dat");
}

void applyConstantCurrent(CARLsim& sim, NeuronGroup& grp, float val) {
    std::fill(grp.background_current.begin(), grp.background_current.end(), val);
    sim.setExternalCurrent(grp.id, grp.background_current);
}

void applySettlePhaseFixedCurrent(CARLsim& sim,
                                 NeuronGroup& grp_g0,
                                 NeuronGroup& grp_g1,
                                 NeuronGroup& grp_g2,
                                 Monitors& mons,
                                 const SimConfig& cfg,
                                 const string& suffix,
                                 NoiseDrive& noise) {
    constexpr int blockDurationMs = 500;
    constexpr int originalBaselineMs = 5000;
    constexpr float maxBlockFiringRateHz = 250.0f;
    const bool biologicalRest = suffix == "_rest";
    const int baselineMs = biologicalRest ? cfg.initSettleDuration : cfg.patternSettleDuration;
    if (cfg.initSettleDuration != originalBaselineMs ||
        baselineMs <= 0 || baselineMs % blockDurationMs != 0) {
        cerr << "Invalid settling duration: biology must be exactly 5000 ms; "
             << "each phase must comprise whole 500-ms blocks.\n";
        exit(1);
    }

    std::array<NeuronGroup*, 3> groups = {{&grp_g0, &grp_g1, &grp_g2}};
    const std::array<float, 3> background = {{
        cfg.i_g0_base, cfg.i_g1_base, cfg.i_g2_base
    }};
    for (int g = 0; g < 3; ++g) {
        applyConstantCurrent(sim, *groups[g], background[g]);
    }

    const std::array<SpikeMonitor*, 3> spikeMons = {{mons.SM0, mons.SM1, mons.SM2}};
    const std::array<NeuronMonitor*, 3> voltageMons = {{mons.NM0, mons.NM1, mons.NM2}};
    const std::array<int, 3> groupSizes = {{cfg.n0, cfg.n1, cfg.n2}};
    const std::array<std::string, 3> groupNames = {{cfg.name0, cfg.name1, cfg.name2}};
    std::array<int, 3> previousCumulativeSpikes = {{0, 0, 0}};
    if (!biologicalRest) {
        for (int group = 0; group < 3; ++group) {
            spikeMons[group]->stopRecording();
            previousCumulativeSpikes[group] = spikeMons[group]->getPopNumSpikes();
            spikeMons[group]->startRecording();
        }
    }

    const std::string rateFile = cfg.trialFolder + "/rest_firing_rates" + suffix + ".csv";
    std::ofstream rates(rateFile);
    if (!rates.is_open()) {
        cerr << "Cannot write original 500-ms firing-rate file: " << rateFile << "\n";
        exit(1);
    }
    rates << "i,Neuron_groups,total_spikes,firing_rate\n";

    std::ofstream originalVoltageCsv;
    if (biologicalRest) {
        originalVoltageCsv.open(cfg.trialFolder + "/voltages.csv");
        if (!originalVoltageCsv.is_open()) {
            cerr << "Cannot write original biological voltages.csv\n";
            exit(1);
        }
        originalVoltageCsv
            << "//i,ms,i*ms,Neuron_groupID,Neuron_group,mean_voltage\n";
    }

    const int nBlocks = baselineMs / blockDurationMs;
    for (int block = 0; block < nBlocks; ++block) {
        int elapsedInBlock = 0;
        if (noise.enabled) {
            for (int ms = 0; ms < blockDurationMs; ++ms) {
                const int absoluteMs = block * blockDurationMs + ms;
                for (int g = 0; g < 3; ++g) {
                    NeuronGroup& population = *groups[g];
                    noise.fill(population.background_current, g, background[g], false);
                    if (biologicalRest && cfg.startupStimNeurons[g] > 0 &&
                        absoluteMs < cfg.startupStimDurationMs[g]) {
                        std::fill(population.background_current.begin(),
                                  population.background_current.begin()
                                      + cfg.startupStimNeurons[g],
                                  cfg.startupStimCurrent[g]);
                    }
                    sim.setExternalCurrent(population.id, population.background_current);
                }
                sim.runNetwork(0, 1);
            }
            elapsedInBlock = blockDurationMs;
        }
        while (elapsedInBlock < blockDurationMs) {
            const int absoluteMs = block * blockDurationMs + elapsedInBlock;
            int chunkMs = blockDurationMs - elapsedInBlock;
            for (int g = 0; g < 3; ++g) {
                if (biologicalRest && cfg.startupStimNeurons[g] > 0 &&
                    absoluteMs < cfg.startupStimDurationMs[g]) {
                    chunkMs = std::min(chunkMs,
                        cfg.startupStimDurationMs[g] - absoluteMs);
                }
            }
            for (int g = 0; g < 3; ++g) {
                NeuronGroup& population = *groups[g];
                std::fill(population.background_current.begin(),
                          population.background_current.end(), background[g]);
                if (biologicalRest && cfg.startupStimNeurons[g] > 0 &&
                    absoluteMs < cfg.startupStimDurationMs[g]) {
                    std::fill(population.background_current.begin(),
                              population.background_current.begin()
                                  + cfg.startupStimNeurons[g],
                              cfg.startupStimCurrent[g]);
                }
                sim.setExternalCurrent(population.id, population.background_current);
            }
            sim.runNetwork(0, chunkMs);
            elapsedInBlock += chunkMs;
        }

        for (int group = 0; group < 3; ++group) {
            spikeMons[group]->stopRecording();
            voltageMons[group]->stopRecording();
            if (biologicalRest) {
                const auto v = voltageMons[group]->getVectorV();
                constexpr int maxMonitoredNeurons = 128;
                const size_t expectedRows = static_cast<size_t>(
                    std::min(groupSizes[group], maxMonitoredNeurons) + 1);
                const size_t expectedSamples = static_cast<size_t>(blockDurationMs);
                const size_t actualSamples = v.empty() ? 0 : v.back().size();
                if (v.size() != expectedRows || actualSamples != expectedSamples) {
                    cerr << "Unexpected CARLsim voltage monitor shape: block=" << block
                         << ", group=" << groupNames[group]
                         << ", rows=" << v.size() << " (expected " << expectedRows << ")"
                         << ", samples=" << actualSamples << " (expected "
                         << expectedSamples << ").\n";
                    exit(1);
                }
                const auto& meanVoltage = v.back();
                for (int ms = 0; ms < blockDurationMs; ++ms) {
                    originalVoltageCsv << block << ',' << ms << ','
                        << block * blockDurationMs + ms << ','
                        << group << ',' << groupNames[group] << ','
                        << meanVoltage[ms] << '\n';
                }
            }
        }

        bool excessiveFiring = false;
        for (int group = 0; group < 3; ++group) {
            const int cumulative = spikeMons[group]->getPopNumSpikes();
            const int blockSpikes = cumulative - previousCumulativeSpikes[group];
            previousCumulativeSpikes[group] = cumulative;
            if (blockSpikes < 0 || groupSizes[group] <= 0) {
                cerr << "Invalid persistent spike count for group " << group << "\n";
                exit(1);
            }
            const float hz = static_cast<float>(blockSpikes) * 1000.0f
                             / (static_cast<float>(groupSizes[group]) * blockDurationMs);
            rates << block << ',' << groupNames[group] << ','
                  << blockSpikes << ',' << hz << '\n';
            if (hz > maxBlockFiringRateHz) {
                cerr << "Excessive 500-ms population firing: block=" << block
                     << " group=" << groupNames[group] << " rate=" << hz
                     << " Hz (threshold 250 Hz). Rejecting this candidate.\n";
                excessiveFiring = true;
            }
        }
        rates.flush();
        if (excessiveFiring) {
            exit(2);
        }

        if (block + 1 < nBlocks) {
            for (int group = 0; group < 3; ++group) {
                spikeMons[group]->startRecording();
                voltageMons[group]->startRecording();
            }
        }
    }
    for (int g = 0; g < 3; ++g) {
        applyConstantCurrent(sim, *groups[g], background[g]);
    }
}

void applyOriginalMemoryKickoff(CARLsim& sim,
                                NeuronGroup& grp_pc,
                                NeuronGroup& grp_basket,
                                NeuronGroup& grp_mfa,
                                const SimConfig& cfg,
                                NoiseDrive& noise) {
    if (noise.enabled) {
        std::array<NeuronGroup*, 3> groups = {{&grp_pc, &grp_basket, &grp_mfa}};
        const std::array<float, 3> base = {{cfg.i_g0_base, cfg.i_g1_base, cfg.i_g2_base}};
        for (int ms = 0; ms < cfg.memoryStartupDurationMs; ++ms) {
            for (int g = 0; g < 3; ++g) {
                noise.fill(groups[g]->background_current, g, base[g], false);
            }
            for (int j = 0; j < cfg.memoryStartupNeurons; ++j) {
                const int neuronId = cfg.memoryStartupStride * (j + 1);
                if (neuronId < grp_pc.range) {
                    grp_pc.background_current[neuronId] = cfg.memoryStartupCurrent;
                }
            }
            for (int g = 0; g < 3; ++g) {
                sim.setExternalCurrent(groups[g]->id, groups[g]->background_current);
            }
            sim.runNetwork(0, 1);
        }
        for (int g = 0; g < 3; ++g) {
            applyConstantCurrent(sim, *groups[g], base[g]);
        }
        return;
    }
    applyConstantCurrent(sim, grp_pc, cfg.i_g0_base);
    applyConstantCurrent(sim, grp_basket, cfg.i_g1_base);
    applyConstantCurrent(sim, grp_mfa, cfg.i_g2_base);
    for (int j = 0; j < cfg.memoryStartupNeurons; ++j) {
        const int neuronId = cfg.memoryStartupStride * (j + 1);
        if (neuronId < grp_pc.range) {
            grp_pc.background_current[neuronId] = cfg.memoryStartupCurrent;
        }
    }
    sim.setExternalCurrent(grp_pc.id, grp_pc.background_current);
    sim.runNetwork(0, cfg.memoryStartupDurationMs);
    applyConstantCurrent(sim, grp_pc, cfg.i_g0_base);
}

void applySweepingStimulationFixedCurrent(CARLsim& sim, NeuronGroup& grp,
                              const std::vector<std::vector<int>>& patterns,
                              const SimConfig& cfg) {
    for (size_t a = 0; a < patterns.size(); a++) {
        const std::vector<int>& activePat = patterns[a];
        int currentStimSize = activePat.size();
        if (currentStimSize == 0) continue;

        if (cfg.numSpikes <= 0 || cfg.stepDuration <= 0 || cfg.stimDuration <= 0) {
            cerr << "Invalid stimulus timing (numSpikes, stepDuration, stimDuration must be positive).\n";
            exit(1);
        }
        const int stepsPerSweep = (cfg.stimDuration / cfg.numSpikes) / cfg.stepDuration;
        if (stepsPerSweep <= 0) {
            cerr << "Invalid stimulus timing: zero steps per sweep.\n";
            exit(1);
        }

        for (int k = 0; k < currentStimSize; k++) {
            int neuronId = activePat[k];
            grp.background_current[neuronId] = cfg.i_g0_base;
        }

        for (int sweep = 0; sweep < cfg.numSpikes; sweep++) {
            for (int step = 0; step < stepsPerSweep; step++) {
                const int startIdx = (step * currentStimSize) / stepsPerSweep;
                const int endIdx = ((step + 1) * currentStimSize) / stepsPerSweep;

                std::vector<int> stimulatedNow;
                for (int k = startIdx; k < endIdx && k < currentStimSize; k++) {
                    int neuronId = activePat[k];
                    grp.background_current[neuronId] = cfg.injectedCurrent;
                    stimulatedNow.push_back(neuronId);
                }

                sim.setExternalCurrent(grp.id, grp.background_current);
                sim.runNetwork(0, cfg.stepDuration);

                for (int neuronId : stimulatedNow) {
                    grp.background_current[neuronId] = cfg.i_g0_base;
                }
            }
        }

        for (int k = 0; k < currentStimSize; k++) {
            int neuronId = activePat[k];
            grp.background_current[neuronId] = cfg.i_g0_base;
        }

        sim.setExternalCurrent(grp.id, grp.background_current);
        sim.runNetwork(0, cfg.interStimInterval);
    }
}

void applySweepingStimulationNoisy(CARLsim& sim,
                                   NeuronGroup& grp_pc,
                                   NeuronGroup& grp_basket,
                                   NeuronGroup& grp_mfa,
                                   const std::vector<std::vector<int>>& patterns,
                                   const SimConfig& cfg,
                                   NoiseDrive& noise) {
    std::array<NeuronGroup*, 3> groups = {{&grp_pc, &grp_basket, &grp_mfa}};
    const std::array<float, 3> base = {{cfg.i_g0_base, cfg.i_g1_base, cfg.i_g2_base}};
    auto runOneMs = [&](bool patternWindow, const std::vector<int>* stimulated) {
        for (int g = 0; g < 3; ++g) {
            noise.fill(groups[g]->background_current, g, base[g], patternWindow);
        }
        if (stimulated != nullptr) {
            for (int neuronId : *stimulated) {
                grp_pc.background_current[neuronId] = cfg.injectedCurrent;
            }
        }
        for (int g = 0; g < 3; ++g) {
            sim.setExternalCurrent(groups[g]->id, groups[g]->background_current);
        }
        sim.runNetwork(0, 1);
    };

    for (size_t a = 0; a < patterns.size(); a++) {
        const std::vector<int>& activePat = patterns[a];
        const int currentStimSize = activePat.size();
        if (currentStimSize == 0) continue;

        if (cfg.numSpikes <= 0 || cfg.stepDuration <= 0 || cfg.stimDuration <= 0) {
            cerr << "Invalid stimulus timing (numSpikes, stepDuration, stimDuration must be positive).\n";
            exit(1);
        }
        const int stepsPerSweep = (cfg.stimDuration / cfg.numSpikes) / cfg.stepDuration;
        if (stepsPerSweep <= 0) {
            cerr << "Invalid stimulus timing: zero steps per sweep.\n";
            exit(1);
        }

        for (int sweep = 0; sweep < cfg.numSpikes; sweep++) {
            for (int step = 0; step < stepsPerSweep; step++) {
                const int startIdx = (step * currentStimSize) / stepsPerSweep;
                const int endIdx = ((step + 1) * currentStimSize) / stepsPerSweep;
                std::vector<int> stimulatedNow;
                for (int k = startIdx; k < endIdx && k < currentStimSize; k++) {
                    stimulatedNow.push_back(activePat[k]);
                }
                for (int ms = 0; ms < cfg.stepDuration; ++ms) {
                    runOneMs(true, &stimulatedNow);
                }
            }
        }
        for (int ms = 0; ms < cfg.interStimInterval; ++ms) {
            runOneMs(false, nullptr);
        }
    }
}

void executePhase(const string& simBaseName, const string& suffix, int maxPres,
                  const SimConfig& cfg, const std::vector<std::vector<int>>& patterns) {
    enum class Phase { Rest, Train, Full, Partial };
    Phase phase;
    if      (suffix == "_rest")    phase = Phase::Rest;
    else if (suffix == "_train")   phase = Phase::Train;
    else if (suffix == "_full")    phase = Phase::Full;
    else if (suffix == "_partial") phase = Phase::Partial;
    else {
        cerr << "Unknown CA3 phase: " << suffix << "\n";
        exit(1);
    }

    pid_t pid = fork();
    if (pid < 0) { cerr << "OS failed to fork." << endl; exit(1); }

    if (pid == 0) {
        size_t lastSlash = cfg.trialFolder.find_last_of("/\\");
        std::string trialId = (lastSlash == std::string::npos) ? cfg.trialFolder : cfg.trialFolder.substr(lastSlash + 1);
        std::string simName = simBaseName + "_" + trialId;

        CARLsim sim(simName, GPU_MODE, SILENT, cfg.numGPUs, cfg.randSeed);
        CA3Groups netGroups = setupCA3Groups(sim, cfg);
        setupConnections(sim, netGroups, cfg);
        setupSTP(sim, netGroups, cfg);

        if (phase == Phase::Train) {
            setupSTDP(
                sim,
                netGroups.G0,
                netGroups.G0,
                cfg.stdpAlpha,
                cfg.stdpTau
            );
        }

        const bool freshNetwork =
            (phase == Phase::Train || phase == Phase::Rest);

        sim.setIntegrationMethod(RUNGE_KUTTA4, 5);

        FILE* fId = NULL;

        if (!freshNetwork) {
            string weightFile =
                cfg.datFolder + "/network_final.dat";

            fId = fopen(weightFile.c_str(), "rb");

            if (!fId) {
                cerr << "Error: Cannot open generated weights."
                     << endl;
                exit(1);
            }

            sim.loadSimulation(fId);
        }

        Monitors mons;
        setupConfigMonitors(sim, mons, netGroups, cfg, suffix);

        sim.setupNetwork();

        std::string autoGenFile = "results/sim_" + simName + ".dat";
        std::string targetFile = cfg.datFolder + "/sim_" + simName + ".dat";
        rename(autoGenFile.c_str(), targetFile.c_str());

        if (!freshNetwork && fId) {
            fclose(fId);
        }

        setupSetupMonitors(sim, mons, netGroups, cfg, suffix);

        auto getGrp = [&](int name) {
            int start = sim.getGroupStartNeuronId(name);
            int end = sim.getGroupEndNeuronId(name);
            return NeuronGroup{name, (end - start) + 1, std::vector<float>((end - start) + 1, 0.0f)};
        };

        NeuronGroup grp_g0  = getGrp(netGroups.G0);
        NeuronGroup grp_g1   = getGrp(netGroups.G1);
        NeuronGroup grp_g2 = getGrp(netGroups.G2);

        NoiseDrive noise;
        noise.enabled = cfg.noisyDrive;
        noise.mu = cfg.bgNoiseMu;
        noise.sigma = cfg.bgNoiseSigma;
        noise.sigmaPattern0 = cfg.bgNoiseSigmaPattern0;
        noise.rng.seed(static_cast<unsigned>(cfg.randSeed) * 7919u
                       + static_cast<unsigned>(phase));

        auto startPatternMonitors = [&]() {
            mons.SM0->startRecording();
            mons.SM1->startRecording();
            mons.SM2->startRecording();
            mons.NM0->startRecording();
            mons.NM1->startRecording();
            mons.NM2->startRecording();
        };
        auto stopPatternMonitors = [&]() {
            mons.SM0->stopRecording();
            mons.SM1->stopRecording();
            mons.SM2->stopRecording();
            mons.NM0->stopRecording();
            mons.NM1->stopRecording();
            mons.NM2->stopRecording();
        };
        auto isFigure2Checkpoint = [](int p) {
            return p == 0 || p == 20 || p == 40 || p == 50;
        };
        auto saveFigure2Checkpoint = [&](int presentation) {
            if (phase != Phase::Train || !cfg.saveFigure2Weights ||
                !isFigure2Checkpoint(presentation)) return;
            const string filename = cfg.datFolder + "/network" +
                                    std::to_string(presentation) + "p.dat";
            sim.saveSimulation(filename, true);
            cout << "[Figure 2] Saved weights after " << presentation
                 << " training presentations: " << filename << endl;
        };
        auto presentPatterns = [&]() {
            for (int p = 0; p < maxPres; ++p) {
                if (noise.enabled) {
                    applySweepingStimulationNoisy(sim, grp_g0, grp_g1, grp_g2,
                                                  patterns, cfg, noise);
                } else {
                    applySweepingStimulationFixedCurrent(sim, grp_g0, patterns, cfg);
                }
                const int completed = p + 1;
                if (phase == Phase::Train && completed < maxPres) {
                    saveFigure2Checkpoint(completed);
                }
            }
        };

        switch (phase) {
            case Phase::Rest:
                applySettlePhaseFixedCurrent(sim, grp_g0, grp_g1, grp_g2,
                                             mons, cfg, suffix, noise);
                break;

            case Phase::Train:
                sim.startTesting(false);
                applyOriginalMemoryKickoff(sim, grp_g0, grp_g1, grp_g2, cfg, noise);
                applySettlePhaseFixedCurrent(sim, grp_g0, grp_g1, grp_g2,
                                             mons, cfg, suffix, noise);
                startPatternMonitors();
                sim.stopTesting();
                saveFigure2Checkpoint(0);
                presentPatterns();
                sim.startTesting(true);
                if (maxPres > 0) {
                    saveFigure2Checkpoint(maxPres);
                }
                stopPatternMonitors();
                break;

            case Phase::Full:
            case Phase::Partial:
                sim.startTesting(false);
                applyOriginalMemoryKickoff(sim, grp_g0, grp_g1, grp_g2, cfg, noise);
                applySettlePhaseFixedCurrent(sim, grp_g0, grp_g1, grp_g2,
                                             mons, cfg, suffix, noise);
                startPatternMonitors();
                presentPatterns();
                stopPatternMonitors();
                break;
        }

        const string g0Name = safeFileStem(cfg.name0);
        const string g1Name = safeFileStem(cfg.name1);
        const string g2Name = safeFileStem(cfg.name2);

        auto writeSpikeFile = [&](SpikeMonitor* mon, const std::string& groupName) {
            std::ofstream spikeFile(cfg.trialFolder + "/spikes_" + groupName + suffix + ".txt");
            auto neuronSpikeTimes = mon->getSpikeVector2D();
            for (int neuronId = 0; neuronId < neuronSpikeTimes.size(); neuronId++) {
                for (size_t s = 0; s < neuronSpikeTimes[neuronId].size(); s++) {
                    int t = neuronSpikeTimes[neuronId][s];
                    spikeFile << neuronId << " " << t << "\n";
                }
            }
        };

        writeSpikeFile(mons.SM0, g0Name);
        writeSpikeFile(mons.SM1, g1Name);
        writeSpikeFile(mons.SM2, g2Name);

        if (phase == Phase::Train) {
            sim.saveSimulation(cfg.datFolder + "/network_final.dat", true);
            cout << "[" << simBaseName << "] Training Complete." << endl;
        } else {
            cout << "[" << simBaseName << "] Evaluation Complete." << endl;
        }

        exit(0);
    }

    int status;
    waitpid(pid, &status, 0);

    if (WIFEXITED(status) && WEXITSTATUS(status) != 0) {
        cerr << "\n[CRITICAL ERROR] Phase '" << suffix << "' failed with exit code " << WEXITSTATUS(status) << "!\n";
        exit(1);
    }
    else if (WIFSIGNALED(status)) {
        int sig = WTERMSIG(status);
        cerr << "\n[CRITICAL ERROR] Phase '" << suffix << "' crashed with signal " << sig;
        if (sig == 11) {
            cerr << "Segmentation Fault. \n";
        } else if (sig == 9) {
            cerr << " (SIGKILL). Your computer likely ran out of RAM or GPU memory (OOM)!\n";
        } else {
            cerr << ".\n";
        }
        exit(1);
    }
}

int main(int argc, char* argv[]) {
    if (argc < 2) { cerr << "Usage: ./my_ca3 config.txt" << endl; return 1; }

    std::map<std::string, std::string> params = readConfigFile(argv[1]);

    SimConfig cfg;
    cfg.numGPUs        = requireIntParam(params, "num_gpus");
    cfg.randSeed       = requireIntParam(params, "rand_seed");
    cfg.initSettleDuration = requireIntParam(params, "init_settle_duration");
    cfg.patternSettleDuration = requireIntParam(params, "pattern_settle_duration");
    cfg.memoryStartupNeurons = requireIntParam(params, "memory_startup_neurons");
    cfg.memoryStartupStride = requireIntParam(params, "memory_startup_stride");
    cfg.memoryStartupDurationMs = requireIntParam(params, "memory_startup_duration_ms");
    if (cfg.memoryStartupNeurons < 0 || cfg.memoryStartupStride <= 0 ||
        cfg.memoryStartupDurationMs <= 0) {
        cerr << "Invalid original memory startup configuration.\n";
        return 1;
    }
    cfg.optimizationStage = requireStringParam(params, "optimization_stage");
    cfg.restAnalysisStartMs = requireIntParam(params, "rest_analysis_start_ms");
    cfg.restAnalysisEndMs = requireIntParam(params, "rest_analysis_end_ms");

    if (cfg.restAnalysisStartMs < 0 ||
        cfg.restAnalysisEndMs <= cfg.restAnalysisStartMs) {
        cerr << "Invalid resting analysis interval." << endl;
        return 1;
    }

    if (cfg.restAnalysisEndMs > cfg.initSettleDuration) {
        cerr << "Resting analysis interval extends beyond settle phase."
             << endl;
        return 1;
    }

    cfg.i_g0_base = requireFloatParam(params, "i_g0_base");
    cfg.i_g1_base = requireFloatParam(params, "i_g1_base");
    cfg.i_g2_base = requireFloatParam(params, "i_g2_base");

    for (int g = 0; g < 3; ++g) {
        const string id = std::to_string(g);
        cfg.startupStimNeurons[g] = requireIntParam(
            params, "startup_stim_neurons_" + id);
        cfg.startupStimDurationMs[g] = requireIntParam(
            params, "startup_stim_duration_ms_" + id);
        cfg.startupStimCurrent[g] = requireFloatParam(
            params, "startup_stim_current_" + id);
        if (cfg.startupStimNeurons[g] < 0 ||
            cfg.startupStimDurationMs[g] < 0 ||
            (cfg.startupStimNeurons[g] > 0 &&
             cfg.startupStimDurationMs[g] == 0)) {
            cerr << "Invalid startup-stimulation settings for group "
                 << id << ".\n";
            return 1;
        }
    }
    cfg.memoryStartupCurrent = cfg.startupStimCurrent[0];

    auto optionalFloatParam = [&](const std::string& key, float fallback) {
        auto it = params.find(key);
        return (it == params.end() || it->second.empty()) ? fallback : std::stof(it->second);
    };
    cfg.noisyDrive = false;
    for (int g = 0; g < 3; ++g) {
        const string id = std::to_string(g);
        cfg.bgNoiseMu[g] = optionalFloatParam("bg_noise_mu_" + id, 0.0f);
        cfg.bgNoiseSigma[g] = optionalFloatParam("bg_noise_sigma_" + id, 0.0f);
        if (cfg.bgNoiseSigma[g] < 0.0f) {
            cerr << "bg_noise_sigma_" << id << " must not be negative.\n";
            return 1;
        }
        if (cfg.bgNoiseSigma[g] > 0.0f) cfg.noisyDrive = true;
    }
    cfg.bgNoiseSigmaPattern0 = optionalFloatParam("bg_noise_sigma_pattern_0", 0.0f);
    if (cfg.noisyDrive) {
        cout << "Noisy background drive ON: mu=" << cfg.bgNoiseMu[0] << "/" << cfg.bgNoiseMu[1]
             << "/" << cfg.bgNoiseMu[2] << " sigma=" << cfg.bgNoiseSigma[0] << "/"
             << cfg.bgNoiseSigma[1] << "/" << cfg.bgNoiseSigma[2]
             << " pyramidal pattern sigma=" << cfg.bgNoiseSigmaPattern0 << endl;
    }

    cfg.trialFolder       = requireStringParam(params, "trial_folder");
    cfg.datFolder         = cfg.trialFolder + "/dat_files";
    ensureDirectory(cfg.datFolder);
    cfg.injectedCurrent   = requireFloatParam(params, "injected_current");
    cfg.stimDuration      = requireIntParam(params, "stim_duration");
    cfg.interStimInterval = requireIntParam(params, "inter_stim_interval");
    cfg.numPatterns       = requireIntParam(params, "num_patterns");
    cfg.numSpikes         = requireIntParam(params, "num_spikes");
    cfg.stepDuration      = requireIntParam(params, "step_duration");
    cfg.assemblySize      = requireIntParam(params, "assembly_size");
    cfg.stdpAlpha         = requireFloatParam(params, "stdp_alpha");
    cfg.stdpTau           = requireFloatParam(params, "stdp_tau");

    cfg.saveFigure2Weights = false;
    const char* snapshotEnv = std::getenv("CA3_SAVE_FIG2_WEIGHTS");
    if (snapshotEnv != nullptr) {
        const std::string value(snapshotEnv);
        if (value != "0" && value != "1") {
            cerr << "CA3_SAVE_FIG2_WEIGHTS must be 0 or 1.\n";
            return 1;
        }
        cfg.saveFigure2Weights = (value == "1");
    }
    if (params.count("save_figure2_weights")) {
        cfg.saveFigure2Weights = requireBoolParam(params, "save_figure2_weights");
    }

    cfg.n0 = requireIntParam(params, "n_0");
    cfg.n1 = requireIntParam(params, "n_1");
    cfg.n2 = requireIntParam(params, "n_2");
    const std::array<int, 3> populationSizes = {{cfg.n0, cfg.n1, cfg.n2}};
    for (int g = 0; g < 3; ++g) {
        if (cfg.startupStimNeurons[g] > populationSizes[g]) {
            cerr << "Startup stimulus selects " << cfg.startupStimNeurons[g]
                 << " neurons in group " << g << " but population has only "
                 << populationSizes[g] << ".\n";
            return 1;
        }
    }

    cfg.name0    = requireStringParam(params, "group_name_0");
    cfg.name1 = requireStringParam(params, "group_name_1");
    cfg.name2    = requireStringParam(params, "group_name_2");
    cfg.type0    = requireStringParam(params, "group_type_0");
    cfg.type1 = requireStringParam(params, "group_type_1");
    cfg.type2    = requireStringParam(params, "group_type_2");

    auto parseIzh = [&](const std::string& prefix) {
        IzhParams izh;
        izh.C     = requireFloatParam(params, "izh_C_"     + prefix);
        izh.k     = requireFloatParam(params, "izh_k_"     + prefix);
        izh.vr    = requireFloatParam(params, "izh_vr_"    + prefix);
        izh.vt    = requireFloatParam(params, "izh_vt_"    + prefix);
        izh.a     = requireFloatParam(params, "izh_a_"     + prefix);
        izh.b     = requireFloatParam(params, "izh_b_"     + prefix);
        izh.vpeak = requireFloatParam(params, "izh_vpeak_" + prefix);
        izh.c     = requireFloatParam(params, "izh_c_"     + prefix);
        izh.d     = requireFloatParam(params, "izh_d_"     + prefix);
        izh.refractory = requireIntParam(params, "izh_refractory_" + prefix);

        if (izh.refractory < 0) {
            cerr << "Invalid negative refractory period for group "
                 << prefix << "." << endl;
            exit(1);
        }
        return izh;
    };

    cfg.izh0    = parseIzh("0");
    cfg.izh1 = parseIzh("1");
    cfg.izh2    = parseIzh("2");

    auto parseConn = [&](const std::string& prefix) {
        ConnectionParams cp;
        cp.w_init = requireFloatParam(params, "winit_" + prefix);
        cp.w_max  = requireFloatParam(params, "wmax_"  + prefix);
        cp.prob   = requireFloatParam(params, "p_"     + prefix);
        cp.g      = requireFloatParam(params, "g_"     + prefix);
        cp.plastic = requireBoolParam(params, "plastic_" + prefix);
        return cp;
    };

    cfg.conn_00 = parseConn("00");
    cfg.conn_01 = parseConn("01");
    cfg.conn_02 = parseConn("02");

    cfg.conn_10 = parseConn("10");
    cfg.conn_11 = parseConn("11");
    cfg.conn_12 = parseConn("12");

    cfg.conn_20 = parseConn("20");
    cfg.conn_21 = parseConn("21");
    cfg.conn_22 = parseConn("22");

    auto parseSTP = [&](const std::string& prefix) {
        ConnectionSTP stp;
        stp.u        = requireFloatParam(params, "stp_u_" + prefix);
        stp.tau_u    = requireFloatParam(params, "stp_tauu_" + prefix);
        stp.tau_x    = requireFloatParam(params, "stp_taux_" + prefix);
        stp.td_ampa  = requireFloatParam(params, "stp_tdampa_" + prefix);
        stp.td_gabaa = requireFloatParam(params, "stp_tdgabaa_" + prefix);
        return stp;
    };

    cfg.stp_00 = parseSTP("00");
    cfg.stp_01 = parseSTP("01");
    cfg.stp_02 = parseSTP("02");

    cfg.stp_10 = parseSTP("10");
    cfg.stp_11 = parseSTP("11");
    cfg.stp_12 = parseSTP("12");

    cfg.stp_20 = parseSTP("20");
    cfg.stp_21 = parseSTP("21");
    cfg.stp_22 = parseSTP("22");

    int maxPresentationTrain = requireIntParam(params, "max_presentation_train");
    int maxPresentationTest  = requireIntParam(params, "max_presentation_test");
    if (maxPresentationTest != 1) {
        cerr << "Exactly one test presentation per stored pattern is required.\n";
        return 1;
    }
    float testSizeFraction   = requireFloatParam(params, "test_size_fraction");

    int TOTAL_G0_NEURONS = cfg.n0;

    if (cfg.optimizationStage == "RESTING") {
        std::vector<std::vector<int>> noPatterns;
        executePhase("ca3_rest", "_rest", 0, cfg, noPatterns);
        return 0;
    }

    std::vector<std::vector<int>> trainPatterns;
    std::vector<std::vector<int>> testPatterns;
    int testSize = static_cast<int>(cfg.assemblySize * testSizeFraction);
    if (cfg.numPatterns * cfg.assemblySize > TOTAL_G0_NEURONS) {
        cerr << "Error: num_patterns * assembly_size exceeds available group-0 neurons." << endl;
        return 1;
    }

    for (int a = 0; a < cfg.numPatterns; a++) {
        int shift = a * cfg.assemblySize;

        std::vector<int> tPat(cfg.assemblySize);
        std::iota(tPat.begin(), tPat.end(), shift);
        std::shuffle(tPat.begin(), tPat.end(), std::default_random_engine(cfg.randSeed + a));
        trainPatterns.push_back(tPat);
        std::vector<int> pPat;
            for (int neuron_id : tPat) {
                if (neuron_id < shift + testSize) {
                    pPat.push_back(neuron_id);
                }
            }
        testPatterns.push_back(pPat);
    }

    saveVectorOfVectors(trainPatterns, cfg.trialFolder + "/target_assemblies_train.txt");
    saveVectorOfVectors(testPatterns, cfg.trialFolder + "/partial_cues_test.txt");

    std::vector<std::vector<int>> noPatterns;
    executePhase("ca3_rest", "_rest", 0, cfg, noPatterns);

    executePhase("ca3_train",   "_train",   maxPresentationTrain, cfg, trainPatterns);
    executePhase("ca3_full",    "_full",    maxPresentationTest,  cfg, trainPatterns);
    executePhase("ca3_partial", "_partial", maxPresentationTest,  cfg, testPatterns);

    std::ofstream doneFile(cfg.trialFolder + "/simulation_done.txt");
    doneFile << "ok" << std::endl;
    doneFile.close();

    return 0;
}