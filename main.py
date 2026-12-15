import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


df = pd.read_csv("hedging_results.csv")
print(df.head())
print(df.groupby(["scenario","hedger"])["pnl"].agg(["mean", "std"]))


for sc in [0, 0.02]:
    plt.figure()

    for h in ["naive", "oracle", "realist"]:
        subset = df[(df["scenario"]==sc) & (df["hedger"]==h)]
        plt.hist(subset["pnl"], bins=50, alpha=0.5, label=h) 
    if sc == 0:
        name = "Calm market"
        np.linspace(0, 4.5, 50)
    else: 
        name = "Regime switching market"
        np.linspace(-8, 5, 60)
    plt.legend()
    plt.xlabel("Hedging PnL")
    plt.ylabel("Number of paths")
    plt.title(name + ": hedging PnL by hedger")
    plt.savefig("hist_scenario_" + str(sc) + ".png")
plt.show()