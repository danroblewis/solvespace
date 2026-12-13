set -e
apt-get -qq update >/dev/null && apt-get -qq install -y build-essential git cmake ninja-build zlib1g-dev libpng-dev libcairo2-dev libfreetype-dev libjson-c-dev libfontconfig-dev >/dev/null 2>&1
cd /tmp && git clone -q --depth 1 --branch v3.3 https://github.com/solvespace/solvespace ss && cd ss
git submodule -q update --init --depth 1 extlib/libdxfrw extlib/mimalloc extlib/eigen
mkdir build && cd build
cmake -G Ninja .. -DCMAKE_BUILD_TYPE=Release -DENABLE_GUI=OFF -DENABLE_CLI=ON -DENABLE_TESTS=OFF -DENABLE_OPENMP=OFF -DENABLE_LTO=ON \
  -DMI_NO_OPT_ARCH=ON -DCMAKE_C_FLAGS=-march=armv8-a -DCMAKE_CXX_FLAGS=-march=armv8-a -DFORCE_VENDORED_Eigen3=ON > /s/build/cli-cmake.log 2>&1
ninja solvespace-cli > /s/build/cli-ninja.log 2>&1
mkdir -p /s/build/cli && cp bin/solvespace-cli /s/build/cli/ && strip /s/build/cli/solvespace-cli
readelf -d /s/build/cli/solvespace-cli | grep NEEDED
ls -la /s/build/cli
