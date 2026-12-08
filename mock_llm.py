#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
mock_llm.py -- 本地模拟 OpenAI 兼容接口，用于验证 motor_agent 的大模型调用链路

用途:
    在没有真实 API Key 的环境下，验证以下环节是否正确:
      1. 程序写出的 api_request.json 是否为合法 JSON（转义是否正确）
      2. curl 调用是否发出、请求头是否正确
      3. 返回内容是否能被正确解析（含中文 \\uXXXX 转义、换行、引号）

用法:
    python mock_llm.py 8765 &
    export API_KEY="test-key"
    export API_BASE="http://127.0.0.1:8765/v1/chat/completions"
    ./motor_agent.exe data/txt/130_X130_DE_time.txt --desc "测试" --out report_mock.html

注意:
    这是测试夹具，不是作品的一部分。作品运行时不依赖它。
"""

import json
import sys
from http.server import BaseHTTPRequestHandler, HTTPServer

REPLY = (
    "故障机理：外圈固定在轴承座内，故障点每转一周被滚动体碾压一次，"
    "冲击频率为 BPFO。\n"
    "检修步骤：\n"
    "1. 停机、断电、挂牌上锁；\n"
    "2. 拆检外圈滚道，确认剥落范围；\n"
    "3. 更换同型号轴承，核对游隙；\n"
    "4. 检查润滑脂牌号与填充量。\n"
    "备件建议：SKF 6205 深沟球轴承、润滑脂、端盖密封件。\n"
    "风险提示：外圈剥落碎屑会加速滚道损伤，建议 72 小时内安排检修。"
)


class Handler(BaseHTTPRequestHandler):
    def do_POST(self):
        length = int(self.headers.get("Content-Length", 0))
        body = self.rfile.read(length)

        # 校验程序写出的请求体是否为合法 JSON
        try:
            req = json.loads(body.decode("utf-8"))
            model = req.get("model", "?")
            msgs = req.get("messages", [])
            roles = [m.get("role", "?") for m in msgs]
            print("[mock] request ok: model=%s roles=%s auth=%s"
                  % (model, roles,
                     "yes" if self.headers.get("Authorization") else "no"))
            for m in msgs:
                print("[mock] %s: %.120s" % (m.get("role"), m.get("content", "")))
            ok = True
        except Exception as e:
            print("[mock] INVALID JSON: %s" % e)
            ok = False

        if not ok:
            payload = json.dumps({"error": {"message": "bad request"}}).encode("utf-8")
            self.send_response(400)
        else:
            # 故意用 \\uXXXX 形式返回中文，并包含换行与引号，覆盖解析器的转义路径
            payload = json.dumps({
                "id": "mock-1",
                "object": "chat.completion",
                "choices": [{
                    "index": 0,
                    "message": {"role": "assistant", "content": REPLY},
                    "finish_reason": "stop"
                }],
                "usage": {"total_tokens": 128}
            }, ensure_ascii=True).encode("utf-8")
            self.send_response(200)

        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(payload)))
        self.end_headers()
        self.wfile.write(payload)

    def log_message(self, fmt, *args):
        pass


def main():
    port = int(sys.argv[1]) if len(sys.argv) > 1 else 8765
    print("[mock] listening on 127.0.0.1:%d" % port)
    sys.stdout.flush()
    HTTPServer(("127.0.0.1", port), Handler).serve_forever()


if __name__ == "__main__":
    main()
