# Building the simulator

The paper's simulations used **CARLsim 6.0.0 with the CA3 extensions of Kopsick et al. (`JK_CA3_SNN`)**, built with CUDA 11.2 on Ubuntu (GCC, default build type). The exact CARLsim build is included in the data archive (`carlsim6_paper_build.tar.gz`, DOI: to be added); its library `lib/libcarlsim.so.6.0.0` has MD5 `8ac80afe48d0f2fe5f736e2889956264`.

Other CARLsim 6 builds can give slightly different spike trains. To reproduce the paper exactly, use the archived build.

## Steps

```bash
# 1. CARLsim: extract the archived build (gives a folder CARLsim6 with include/ and lib/)
tar -xzf carlsim6_paper_build.tar.gz -C $HOME

# 2. Simulator: from the repository root
mkdir -p build && cd build
cmake -DCARLSIM_ROOT=$HOME/CARLsim6 ..
make
cd ..

# 3. Check that the simulator uses that CARLsim
ldd build/ca3_main | grep libcarlsim      # must point to $HOME/CARLsim6/lib
```

`CMakeLists.txt` points directly at `CARLSIM_ROOT` instead of searching for CARLsim, so a different CARLsim installed elsewhere (for example in `/usr/local`) is not picked up by mistake. `JK_CA3_SNN` must be defined: `src/ca3_main_fixed.cpp` uses the extended short-term plasticity interface of that CARLsim version.

## Check

With the selected network of the 1:10,000 scale (study `ca3_joint_mfa_v1`, trial 153; put `ca3_joint_mfa_v1.db` from the data archive in `study_dbs/`), a short run of two seeds:

```bash
PAPER_QUICK=1 python paper_experiments.py ca3_joint_mfa_v1 153 final
```

reproduces the paper's spike trains exactly (pyramidal rate 0.46 Hz, recall 1.000, strict reconstruction 1.000).
