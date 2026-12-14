"""sidecar：每秒看一次 ~/.gemini/bioflow/outbox/，把驾驶舱交来的任务用 agentapi 投进对话；
每 30 秒看一次各项目的 _runs/events.jsonl，Colab 运行结束就叫醒开跑它的对话（scripts/colab_watch.py）。"""
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "scripts"))
import colab_watch  # noqa: E402
import handoff_core  # noqa: E402
import platform_util as pu  # noqa: E402

if __name__ == "__main__":
    pu.ensure_utf8_stdio()
    if "--once" in sys.argv:
        print(handoff_core.work_once(), colab_watch.watch_once())
        sys.exit(0)
    print("BioFlow 投递助手已启动，ANTIGRAVITY_LS_ADDRESS",
          "已设置" if os.environ.get("ANTIGRAVITY_LS_ADDRESS") else "没有设置", flush=True)
    last_watch = 0.0
    while True:
        try:
            if handoff_core.work_once():
                print(time.strftime("%H:%M:%S"), "投递了任务", flush=True)
        except Exception as e:  # 出错也不退出，下一轮再试
            print("出错：", e, flush=True)
        if time.time() - last_watch >= colab_watch.EVERY:
            last_watch = time.time()
            try:
                n = colab_watch.watch_once()
                if n:
                    print(time.strftime("%H:%M:%S"), f"Colab 运行结束，叫醒了 {n} 个对话", flush=True)
            except Exception as e:  # noqa: BLE001
                print("盯 Colab 出错：", e, flush=True)
        time.sleep(1)
