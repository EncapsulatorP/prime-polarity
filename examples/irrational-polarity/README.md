# Proof of Annoyance

**Can an LLM be annoyed by irrational questions? Or does it just get hot?**

Undecided. Still computing mermaids.

Download [index.html](index.html) and open it locally. Try asking the same cosine question about two irrational rotations separated by 1/1,024. Drag to 511, then choose **Ask again**. Choose **Exact match** for the other extreme. Try 1/9 to see a correlation that is visible before the waves agree.

The dial uses the exact limiting prime correlation of equal-frequency cosine modes. The window charts measure a different statistic, PI = 2 AUC − 1, for the single folded score 2‖nα‖ on primes versus composites. A finite sample can reverse its ranking as the observation interval moves. For fixed irrational α the limiting PI over expanding prefixes is zero.

- [Mathematical argument, references and limits of the claims](notes.md)
- [Pinned Lean project, assumptions and local verification](https://github.com/EncapsulatorP/EncapsulatorP.github.io/tree/4cdc5119e3990e4e1570de75aa758c83be867298/proofs/proof-of-annoyance)
- [All coefficients](irrational_summary.csv) and [12 selected windows](irrational_windows.csv)
- [Exact integer ranking certificate](order-certificate.json) for α = 1/6 + √2 × 10⁻¹⁰

## Rebuild

From the repository root, install the package in editable mode. A map build uses the committed CSVs and the public harmonics API. Opening the HTML needs no installation.

```sh
python3 -m pip install -e ".[dev]"
python3 examples/irrational-polarity/build_map.py --check
python3 -m pytest -q
```

To recompute the data, use Python 3.11 or newer. The first script rewrites the two CSVs. The second verifies integer ordering and writes the certificate. The last embeds the CSVs and exact denominator table into the portable page.

```sh
python3 examples/irrational-polarity/irrational.py
python3 examples/irrational-polarity/certify.py
python3 examples/irrational-polarity/build_map.py
```

The reference run used Python 3.12, NumPy 2.3.5 and mpmath 1.3.0. Trigonometric means may differ at the final digit between platforms. The selected windows deliberately sample a phase cycle. They do not estimate how frequently each sign occurs in a random interval.

The public exhibit is a copy of the generated page. When revising the experiment, edit map.template and the source scripts, rebuild, and update the exhibit from the same output. The verdict buttons are wordplay and stay in the browser.
