#!/usr/bin/env bash
# run_tests.sh -- 在 CWRU 12k 驱动端数据上批量测试，输出混淆矩阵
#
# 用法:
#   ./run_tests.sh [rpm]
#   rpm 默认 1797（对应 0HP 负载工况）
#
# 数据文件命名: data/txt/<编号>_X<编号>_DE_time.txt
# 编号与真实故障类型的对应关系（来自 CWRU 官方数据表）:
#   97  正常基线
#   105 内圈 0.007"    169 内圈 0.014"    209 内圈 0.021"
#   118 滚动体 0.007"  185 滚动体 0.014"  222 滚动体 0.021"
#   130 外圈 0.007"    197 外圈 0.014"    234 外圈 0.021"   (均为 6:00 负载区中心)

set -u
cd "$(dirname "$0")"

RPM="${1:-1797}"
BIN="./bearing_diag.exe"
TXT="data/txt"

if [ ! -x "$BIN" ]; then
    echo "[ERROR] $BIN not found. compile first:"
    echo "        gcc bearing_diag.c -o bearing_diag.exe -lm"
    exit 1
fi

declare -A TRUTH=(
    [97]=normal
    [105]="inner race" [169]="inner race" [209]="inner race"
    [118]=ball        [185]=ball        [222]=ball
    [130]="outer race" [197]="outer race" [234]="outer race"
)

ORDER=(97 105 169 209 118 185 222 130 197 234)

printf "%-6s %-12s %-22s %8s %8s %8s  %s\n" \
       "file" "truth" "verdict" "score" "sig%" "kurt" "judge"
printf -- "---------------------------------------------------------------------------------\n"

correct=0
total=0
CONF_FILE="$(mktemp)"

for id in "${ORDER[@]}"; do
    # 变量名在 CWRU 里是补零的 (X097)，编号 97 需要单独处理
    f="$TXT/${id}_X${id}_DE_time.txt"
    if [ ! -f "$f" ]; then
        pid=$(printf "%03d" "$id")
        f="$TXT/${id}_X${pid}_DE_time.txt"
    fi
    if [ ! -f "$f" ]; then
        printf "%-6s %-12s %s\n" "$id" "${TRUTH[$id]}" "[missing file]"
        continue
    fi

    line=$("$BIN" "$f" --rpm "$RPM" 2>&1 | grep "^SUMMARY" | head -1)
    if [ -z "$line" ]; then
        printf "%-6s %-12s %s\n" "$id" "${TRUTH[$id]}" "[no summary]"
        continue
    fi

    verdict=$(echo "$line" | sed 's/.*verdict=//;s/ score=.*//')
    score=$(echo "$line"   | sed 's/.*score=//;s/ sig=.*//')
    sig=$(echo "$line"     | sed 's/.*sig=//;s/ kurt=.*//')
    kurt=$(echo "$line"    | sed 's/.*kurt=//')

    truth="${TRUTH[$id]}"
    total=$((total + 1))

    if [ "$verdict" = "$truth" ]; then
        judge="OK"
        correct=$((correct + 1))
    elif [ "$verdict" = "abnormal-unmatched" ]; then
        judge="PARTIAL(异常但未匹配类型)"
    else
        judge="WRONG"
    fi

    echo "$truth|$verdict" >> "$CONF_FILE"

    printf "%-6s %-12s %-22s %8s %8s %8s  %s\n" \
           "$id" "$truth" "$verdict" "$score" "$sig" "$kurt" "$judge"
done

printf -- "---------------------------------------------------------------------------------\n"
printf "accuracy: %d / %d\n" "$correct" "$total"

printf "\nconfusion matrix (truth -> verdict):\n"
sort "$CONF_FILE" | uniq -c | while read -r cnt key; do
    t="${key%%|*}"
    v="${key##*|}"
    printf "  %-12s -> %-22s %s\n" "$t" "$v" "$cnt"
done
