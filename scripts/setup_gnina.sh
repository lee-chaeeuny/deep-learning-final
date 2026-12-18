#!/usr/bin/env bash
# GNINA 실행 환경 준비 (x86_64 리눅스, GPU 없음)
# 교안은 22 GB Docker 이미지를 쓰지만, 공식 정적 바이너리 + pip CUDA 런타임으로 대체한다.
set -e
cd "$(dirname "$0")/.."

echo "=== 1. gnina 정적 바이너리 (1.9 GB) ==="
if [ ! -x tools/gnina ]; then
  mkdir -p tools
  curl -L --progress-bar -o tools/gnina \
    https://github.com/gnina/gnina/releases/download/v1.3.3/gnina.cuda12.8.static
  chmod +x tools/gnina
fi

echo "=== 2. CUDA 런타임 (GPU 없어도 로더가 요구한다) ==="
pip install -q nvidia-cudnn-cu12 nvidia-cublas-cu12 nvidia-cuda-runtime-cu12 \
  nvidia-cusparse-cu12 nvidia-cufft-cu12 nvidia-cusolver-cu12 \
  nvidia-curand-cu12 nvidia-nvjitlink-cu12

echo "=== 3. 화학 라이브러리 ==="
pip install -q "rdkit>=2024.3" numpy pandas

NV=$(python3 -c "import nvidia, os; print(os.path.dirname(nvidia.__file__))")
LDP=$(ls -d "$NV"/*/lib 2>/dev/null | tr '\n' ':')
echo "export LD_LIBRARY_PATH=$LDP\$LD_LIBRARY_PATH" > tools/gnina_env.sh
echo "export GNINA=$(pwd)/tools/gnina" >> tools/gnina_env.sh

echo "=== 4. 확인 ==="
# shellcheck disable=SC1091
source tools/gnina_env.sh
"$GNINA" --version
echo
echo "준비 끝. 앞으로 쓸 때마다 :  source tools/gnina_env.sh"
