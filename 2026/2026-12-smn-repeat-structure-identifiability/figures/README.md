# Figures

`render.py` draws `smn-repeat-structure-identifiability.png` (`1600 x 900`) and `smn-repeat-structure-identifiability.svg` directly from `../results/carrier_screening_matrix.csv`, `../results/locus_scale_staircase.csv`, and `../results/paralog_molecule_support.csv` using `lixfig.py`.

## Regenerate

```sh
python3 figures/render.py --results-dir results
```

Set `LIXIVIANT_FONT_DIR` to a directory containing Inter and Source Serif 4 TTF/OTF font files and pass `--strict-fonts` to enforce exact publication font metrics.
