#!/usr/bin/env bash
# download_data.sh -- 从 CWRU 官方地址下载轴承数据集并转换为 txt
#
# 用法:
#   ./download_data.sh [输出目录]     默认 data
#
# 下载的是 12k 驱动端(DE)数据，负载 0 HP(约 1797 rpm)。
# 数据来源: 凯斯西储大学轴承数据中心
#   https://engineering.case.edu/bearingdatacenter
# 直链规律: https://engineering.case.edu/sites/default/files/<编号>.mat
#
# 文件编号与故障类型对应关系:
#    97  正常基线
#   105  内圈 0.007"    169  内圈 0.014"    209  内圈 0.021"
#   118  滚动体 0.007"  185  滚动体 0.014"  222  滚动体 0.021"
#   130  外圈 0.007"    197  外圈 0.014"    234  外圈 0.021"   (6:00 负载区中心)

set -u
cd "$(dirname "$0")"

OUT="${1:-data}"
MAT="$OUT/official"
TXT="$OUT/txt"
BASE="https://engineering.case.edu/sites/default/files"

IDS="97 105 118 130 169 185 197 209 222 234"

mkdir -p "$MAT" "$TXT"

echo "downloading $BASE/<id>.mat ..."
for id in $IDS; do
    if [ -s "$MAT/$id.mat" ]; then
        echo "  $id.mat already exists, skip"
        continue
    fi
    ok=0
    for try in 1 2 3; do
        code=$(curl -sL --max-time 180 -o "$MAT/$id.mat" "$BASE/$id.mat" -w "%{http_code}")
        if [ "$code" = "200" ]; then
            echo "  $id.mat ok ($(stat -c%s "$MAT/$id.mat") bytes)"
            ok=1
            break
        fi
        echo "  $id.mat retry $try (http=$code)"
    done
    if [ "$ok" = "0" ]; then
        echo "  [ERROR] failed to download $id.mat"
    fi
done

echo "converting .mat -> .txt ..."
python mat2txt.py "$MAT" "$TXT"

echo "done. run: bash run_tests.sh 1797"
