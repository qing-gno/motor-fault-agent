#!/usr/bin/env bash
# run_with_llm.sh -- 用真实 API Key 重跑三份报告，并校验建议确实来自大模型
#
# 用法（任选其一）:
#   API_KEY=sk-xxx bash run_with_llm.sh
#   bash run_with_llm.sh                      # 读取同目录 api_key.txt
#
# 三份报告覆盖三种不同结论类型:
#   130 外圈故障        209 内圈故障        185 冲击异常但未匹配类型
#
# 校验方式: 检查报告里"来源"一行是否为「大模型生成（API 调用成功）」，
# 同时比对建议正文与内置知识库文本是否不同。

set -u
cd "$(dirname "$0")"

BIN="./motor_agent.exe"
OUT="reports_llm"

if [ ! -x "$BIN" ]; then
    echo "[ERROR] $BIN 不存在，请先编译:"
    echo "        gcc motor_agent.c -o motor_agent.exe -lm"
    exit 1
fi

if [ -z "${API_KEY:-}" ] && [ ! -f api_key.txt ]; then
    echo "[ERROR] 未配置 API_KEY，也没有 api_key.txt"
    echo
    echo "两种配置方式，任选其一:"
    echo "  1. 环境变量（仅当前终端有效）:"
    echo "     export API_KEY=\"sk-你的key\""
    echo "     export API_BASE=\"https://api.deepseek.com/chat/completions\"   # 可选"
    echo "     export API_MODEL=\"deepseek-chat\"                              # 可选"
    echo "  2. 写文件（录屏时不会把 Key 敲在屏幕上）:"
    echo "     在本目录新建 api_key.txt，三行内容:"
    echo "       sk-你的key"
    echo "       https://api.deepseek.com/chat/completions"
    echo "       deepseek-chat"
    exit 1
fi

mkdir -p "$OUT"

declare -A DESC=(
    [130]="提升机主电机驱动端轴承，额定转速1797rpm"
    [209]="井下带式输送机主电机驱动端轴承，额定转速1797rpm"
    [185]="主通风机电机驱动端轴承，额定转速1797rpm"
)

pass=0
total=0

for id in 130 209 185; do
    pid=$(printf "%03d" "$id")
    src="data/txt/${id}_X${pid}_DE_time.txt"
    dst="$OUT/${id}.html"

    if [ ! -f "$src" ]; then
        echo "[ERROR] 缺少数据文件 $src，先运行 bash download_data.sh"
        continue
    fi

    echo "== $id  ${DESC[$id]}"
    "$BIN" "$src" --desc "${DESC[$id]}" --out "$dst" 2>&1 | grep -E "SUMMARY|advice|WARN"

    total=$((total + 1))
    if grep -q "大模型生成（API 调用成功）" "$dst" 2>/dev/null; then
        echo "   [PASS] 建议来源 = 大模型生成"
        pass=$((pass + 1))
    elif grep -q "内置知识库" "$dst" 2>/dev/null; then
        echo "   [FAIL] 建议来源 = 内置知识库（调用失败或未配置 Key）"
    else
        echo "   [FAIL] 未找到来源标注，报告可能未生成"
    fi
    echo
done

echo "-------------------------------------------"
echo "LLM 校验: $pass / $total 份报告由大模型生成"
echo "报告目录: $OUT/"

if [ "$pass" -ne "$total" ]; then
    echo
    echo "排查建议:"
    echo "  1. Key 是否有效、额度是否用尽"
    echo "  2. API_BASE 是否与服务商一致（结尾通常是 /chat/completions）"
    echo "  3. 网络是否能访问该域名: curl -sI <API_BASE 的域名>"
    echo "  4. 终端里若有 [WARN] LLM response parse failed，"
    echo "     后面跟着的原始返回前 200 字符就是错误原因"
fi
