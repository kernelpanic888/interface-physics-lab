"""Draw the FIP-32 figure in both reader languages."""
import json
from pathlib import Path
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
records = json.loads((root / "adjacent_swaps.json").read_text())["records"]
pairs = sorted({(p["a"], p["b"]) for p in records})
for lang in ("ru", "en"):
    ru = lang == "ru"
    plt.style.use("dark_background")
    fig, axes = plt.subplots(2, 3, figsize=(12, 6), sharex=True, sharey=True, layout="constrained")
    fig.set_facecolor("#081612")
    for ax, (a, b) in zip(axes.flat, pairs):
        group = [p for p in records if (p["a"], p["b"]) == (a, b)]
        ax.set_facecolor("#0e211b")
        ax.axhline(0, color="gray", lw=.8)
        x = [p["delay"] for p in group]
        ax.plot(x, [p["predicted"] for p in group], color="#ffac84", label="Прогноз" if ru else "Forecast")
        ax.scatter(x, [p["observed"] for p in group], s=10, color="#79f5b0", label="Измерение" if ru else "Measured")
        ax.set_title(a.replace("G","").upper()+"  /  "+b.replace("G","").upper(), fontsize=13)
        ax.set_ylim(-.72,.72)
    axes.flat[0].legend(loc="lower left", fontsize=9)
    fig.suptitle("Что меняется, если переставить две операции?" if ru else "What changes when two operations trade places?", fontsize=20)
    fig.supxlabel("Задержка (шкала архива)" if ru else "Delay (archive units)")
    fig.supylabel("Разница вероятностей исхода 0" if ru else "Difference in probability of outcome 0")
    fig.savefig(root / "../../reader/interface-principle/figures" / f"fip-32-{lang}.png", dpi=125)
    plt.close(fig)
