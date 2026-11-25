"""直接运行：读取已有亮温，输出逐通道 h / RMSE；不运行正演。"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT/'analysis'))
from observation_metrics import write_comparison

# 修改为需要比较的已完成结果；输出保存在本项目 results/observation_metrics/。
PRODUCT_FILE = Path('/home/heym/project/FY3G/data/snow_sea/20240104_2046_10to160/DOTLRT_TB_20240104_2046_10to160_MPH_G16.mat')
OBSERVATION_FILE = None  # HF：同场景多份HDF时填写；Pro/ISMAR使用结果内记录的观测。

if __name__ == '__main__':
    write_comparison(PRODUCT_FILE, ROOT, OBSERVATION_FILE)
