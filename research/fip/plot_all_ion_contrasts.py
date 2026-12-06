"""Per-run change in contrast RMSE relative to the zero forecast."""
import json
from pathlib import Path
from math import sqrt
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
runs=json.loads((root/"all_ion_contrasts.json").read_text())["runs"]
changes=[100*(sqrt(r["scores"]["all"]["model"])-sqrt(r["scores"]["all"]["zero"])) for r in runs]
for ru in (True,False):
    plt.style.use("dark_background")
    fig,ax=plt.subplots(figsize=(8,4),layout="constrained")
    fig.patch.set_facecolor("#091914")
    ax.set_facecolor("#10241d")
    ax.barh([r["file"][:10].replace("_","-") for r in runs],changes,color=["#82e8a9" if v<0 else "#ffb982" for v in changes])
    ax.axvline(0,color="white",lw=.8)
    ax.invert_yaxis()
    ax.set_xlabel("Изменение ошибки, п. п.    ← точнее           хуже →" if ru else "Change in RMSE, pp    ← better           worse →")
    ax.set_title("Что дала калибровка иона по сравнению с прогнозом нуля" if ru else "Ion calibration versus the zero-contrast forecast")
    fig.savefig(root/("FIP-47-ru.png" if ru else "FIP-47-en.png"),dpi=140)
    plt.close(fig)
