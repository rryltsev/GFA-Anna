import sys, os
from pathlib import Path
base=Path(os.environ.get("LIT_TORCH_ENV","C:/ProgramData/miniconda3/envs/snowflake"))
if base.exists():
    sys.path.append(str(base/'Lib/site-packages'))
    _h=os.add_dll_directory(str(base/'Library/bin'))
import torch
torch.set_num_threads(1)
