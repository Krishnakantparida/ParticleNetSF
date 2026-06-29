# Mass Ratio Histograms

Standalone ROOT/C++ workspace for plotting the event yield versus
`fj_1_sdmass / fj_1_rawmass` after the baseline cuts and matching definitions
used in `make2DTemplates.C`.

The program produces five combined histograms:

- `nominal_mc`: combined diboson, singletop, ttbar-powheg, and w from `mc_nom`
- `jes_up`: combined diboson, singletop, ttbar-powheg, and w from `mc_sys/jes_up`
- `jes_down`: combined diboson, singletop, ttbar-powheg, and w from `mc_sys/jes_down`
- `jer_up`: combined diboson, singletop, ttbar-powheg, and w from `mc_sys/jer_up`
- `jer_down`: combined diboson, singletop, ttbar-powheg, and w from `mc_sys/jer_down`

It also saves a single overlay plot with nominal, `jes_up`, `jes_down`,
`jer_up`, and `jer_down` together. The ratio panel shows each variation divided
by the nominal histogram.

## Build

```bash
make
```

This builds two executables:

- `mass_ratio_histograms`: plots `fj_1_sdmass / fj_1_rawmass`
- `pt_ratio_histograms`: plots `fj_1_sdpt / fj_1_pt`, where `fj_1_sdpt` is
  computed from the four-vector sum of `fj_1_sj1` and `fj_1_sj2`

## Run

Using the placeholder paths from the request:

```bash
./mass_ratio_histograms
```

For the soft-drop pt ratio:

```bash
./pt_ratio_histograms
```

Using real input directories:

```bash
./mass_ratio_histograms \
  --nominal-dir /real/path/to/mc_nom \
  --systematics-dir /real/path/to/mc_sys \
  --output-dir ratio_histograms
```

Useful options:

```text
--tree Events
--lumi 109.08
--score fj_1_tau21
--wp-min 0.00
--wp-max 0.45
--wp-region both        # pass, fail, both, or none
--match inclusive       # inclusive, p3, p2, or p1
--pt-min 200
--pt-max 800
--bins 60
--ratio-min 0
--ratio-max 1.2
--unweighted
```

Default selection is the W-baseline region visible in `make2DTemplates.C`:

```text
passmetfilters && passMuTrig
abs(fj_1_eta) < 2.4
fj_1_pt >= 200
fj_1_pt < 800
leptonicW_pt > 150
fj_1_rawmass > 0
fj_1_sdmass > 0
0 < fj_1_tau21 <= 0.75
```

The `--match` option applies the p3, p2, or p1 matching definitions copied from
`make2DTemplates.C`; `inclusive` keeps the full selected sample.
