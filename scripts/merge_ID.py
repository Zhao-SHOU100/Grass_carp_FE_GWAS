import sys
import pandas as pd

if __name__ == "__main__":
    if len(sys.argv) != 4:
        print(f"Usage: python {sys.argv[0]} <tab1> <tab2> <prefix_output>")
        sys.exit(1)
 
    tab1 = sys.argv[1]
    tab2 = sys.argv[2]
    prefix = sys.argv[3]

    small_df = pd.read_csv(tab1, sep="\t")

    large_df = pd.read_csv(tab2, sep="\t", 
                            low_memory=False)

    result = pd.merge(
        small_df,
        large_df,
        on=["ID"],
        how="inner"
    )

    result.to_csv(prefix + ".tab", sep="\t", index=False, na_rep="NA")
