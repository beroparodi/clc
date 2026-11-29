Code and data of "How bright will a comet get? A physical magnitude law" and its supplementary material

Python 3 code (numpy and scipy; tested with Python 3.13, numpy 2.5, scipy 1.18) that reproduces the
numbers, tables and figures of the paper. Keep all files in one folder and run each script from
there. EXERCISES.txt suggests how to use the code and the data in a course.

Scripts of the paper and its supplementary material (Eq., Sec., Fig. and Table numbers as in the paper;
"Fig. S..." is in the supplementary material):

  model.py                 The physical law, Eq. (14): nucleus + coma fed by up to three ices on
                           separate patches; fits of the coma constant (used by the scripts below)
  fig_eta_n.py             Fig. 2: eta(r) and n_C(r) for CO, CO2 and water, and n for three ices on
                           separate patches (fig_eta_n_part1.tex, fig_eta_n_part2.tex, fig_mix.tex)
  alt_figs.py              Fig. 3 (the empirical law as a tangent) and Table II (the dimming D(x))
  fig_red2.py              Fig. 4: Hale-Bopp and 12P/Pons-Brooks, both laws fitted to the early arc
  fig_hb.py, hb_gas.py     Fig. S1a, b: Hale-Bopp production rates and whole apparition
  fig_l3.py                Fig. S1c: C/2019 L3 (ATLAS), two ices on separate patches
  fig_forecast.py          Fig. S2a: 12P/Pons-Brooks, forecasts and whole apparition
  un271_panel.py           Fig. S2b: C/2014 UN271 (with un271_cobs_table.py, the COBS check)
  hindsight_arcs.py        Whole apparitions in hindsight, both laws fitted before and after
                           perihelion, and the test with grain speeds set by gas drag (last
                           paragraph of the 24-comet section of the supplementary material; Sec. VII)
  revision_checks.py       Fixed indices 2.5-4 and the limit n = 3 in the forecast test, 12P fitted
                           from its outburst on, and the switch-on distance as a free constant
                           (supplement, Exercises 3, 6, 10, 11 and the 24-comet section)
  physics_check.py         Checks of Eq. (12) against numerical derivatives and of numbers in the text
  hb_example.py            The numbers of the Hale-Bopp example (Sec. VI)
  hbEMP78_CO_OH.txt        Hale-Bopp CO and OH production rates (Biver et al., tabulated data)

Scripts written for an earlier, research version of the paper, which the scripts above import. Their
comments use that version's numbering: there the empirical law is Eq. (1) and the physical law Eq. (14);
the power balance is Eqs. (8)-(11) in both versions.

  un271_model.py           Energy balance (Eqs. 8-11) at the subsolar point, on the sunlit
                           hemisphere of a slow rotator and for an isothermal body; nucleus +
                           coma model (Eqs. 2-7); analysis of comet C/2014 UN271 (Sec. IV A),
                           worked examples of the notes, Monte Carlo slope k
  un271_orbit.py           Two-body orbit of C/2014 UN271 and the Earth (note on the orbit)
  backtest.py              Backtest (Sec. III): SOHO/SWAN exponents, baselines (fixed p, fixed
                           band), medians by perihelion distance for long- and short-period
                           comets, criterion (ii) for all comets with known radii, dust mantle;
                           comet C/2017 K2 (incl. the CRIRES+ water ratio), comet NEOWISE,
                           3I/ATLAS, long-period comets (Lacerda et al. 2025; Holt et al. 2026)
  swan_data.py             SWAN water-production power laws of Combi et al. (2019) and later
                           papers (2015-2025, incl. 3I/ATLAS); SWAN rates of C/2017 K2 and
                           C/2022 E3 (Combi et al. 2025) and our fits to them
  forecast_test.py         Forecasts of Eq. (14) against the empirical law, Eq. (1), for 25
                           COBS light curves (Sec. III C and its note), with the switch-on flag
                           and the comparison of flagged comets with the rest, and with two ices
                           (CO or CO2 + water, both constants fitted): fit on the first half,
                           forecast rms on the second half, against Eq. (1) with n fitted and
                           with n fixed at 3.5 and 4; criterion (iii); hindsight fits; forecasts
                           with subsolar water imposed (C/1995 O1, C/2023 A3)
  cobs_un271.py            Test of the C/2014 UN271 forecast with COBS photometry (Sec. IV A,
                           Fig. 4): conversion to r' in 6", offsets for all cases, observers,
                           coma profile from the apertures, time trend of the residuals, the
                           filtered calibration points for both conversions
  predictions.py           Forecasts: C/2014 UN271 (all cases, robustness of the CO2 inference:
                           subsolar vs hemisphere, albedo, emissivity and gas-drag grain speed;
                           pre-discovery test and coma shares in 6" and 1"; one-line formula,
                           Eq. 14), C/2025 Y1 and C/2024 T5 (JPL orbits; check of Barker's
                           parabolic equation)
  earlier_model_revisited.py  Exploration, not used in the paper: the six comets of the earlier
                           model, Parodi (2013) (standalone)
  cobs/un271_cobs.csv      The COBS records of C/2014 UN271 (COBS Comet Observation Database,
                           https://cobs.si; licensed CC BY-NC-SA 4.0, not CC BY)
  whole_apparitions.py     Whole-apparition fits (Sec. III C, Fig. 4): one mu, one mu before and one
                           after perihelion (mu_post/mu_pre), and Eq. (1); writes
                           whole_apparitions.pdf, the figure for all 25 comets
  whole_apparitions.pdf    That figure
  bin_cobs.py              The binning rule of the forecast test; --fetch downloads the COBS
                           records of all its comets but C/2014 UN271 (internet needed)
  cobs/cobs_lightcurves.txt  Binned COBS light curves of the 25 comets (median per bin;
                           CC BY-NC-SA 4.0, see cobs/README.txt)

Usage (running times on a laptop):
       python un271_model.py          (seconds)
       python backtest.py             (about 20 s)
       python backtest.py fig2        (coordinates of Fig. 3, the p-q diagram)
       python backtest.py fign        (coordinates of Fig. 2, the activity index)
       python predictions.py          (seconds; prints the coordinates of the hemisphere curve of Fig. 4)
       python cobs_un271.py           (seconds)
       python forecast_test.py        (about three minutes)
       python whole_apparitions.py    (about a minute; fig4 prints the coordinates of Fig. 4)
       python earlier_model_revisited.py
       python fig_eta_n.py, alt_figs.py, fig_red2.py, fig_hb.py, hb_gas.py, fig_l3.py,
              fig_forecast.py, physics_check.py, hb_example.py   (seconds each)
       python un271_panel.py          (seconds)
       python hindsight_arcs.py       (about ten minutes)
       python revision_checks.py      (about ten minutes)

The binned light curves were made from COBS records retrieved on 2026 November 17 (C/2014 UN271:
November 16; see cobs/README.txt). The raw records are not included: bin_cobs.py --fetch downloads
them and bin_cobs.py bins them with the rule of the paper (COBS keeps adding records, so the bins
may change slightly).

License: MIT (code, see LICENSE); the COBS data in cobs/ are CC BY-NC-SA 4.0.
