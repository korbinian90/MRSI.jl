# News

## Changes since the public release of 2026-12-03

Scripts written for the code as first published need these changes.

- **DAT files need MRSITwix.** The raw-file reader is the package MRSITwix in `lib/MRSITwix`. Add it once, after
  MRSI, and load both:

  ```julia
  import Pkg; Pkg.add(url="https://github.com/korbinian90/MRSI.jl", subdir="lib/MRSITwix")
  using MRSI, MRSITwix
  ```

  Without it `read_scan_info` and `read_twix_protocol` are not defined, and `reconstruct_deuterium`,
  `reconstruct_online` and the other entry points have no method for a file name (`MethodError`). Update the two
  together: `pkg> update MRSI MRSITwix`.
- **Scan names.** `:ONLINE`, `:PATREFSCAN`, `:PATREFANDIMASCAN`, `:NOISADJSCAN` and `:PHASCOR` are now `:mrsi`,
  `:reference`, `:prescan`, `:noise` and `:freqdrift`. A measurement from `read_scan_info` still accepts the former
  names; the results of `reconstruct_deuterium` and, with its default scans, `reconstruct_uncombined` use the new
  ones, so
  `reconstruct_deuterium(dat)[:ONLINE]` becomes `reconstruct_deuterium(dat)[:mrsi]`.
- **Measurement parameters.** `ended_with_acqend` is `ended_regularly`. Raw-only protocol values are no longer in
  the measurement; `read_twix_protocol` reads them.
- **Renamed, former names still accepted for one release.** `reconstruct_like_ICE` is `reconstruct_online` (it
  still returns the former keys), the keyword `ice` is `online`, `do_hamming_filter_z=:ice` is `:online`, and
  `frequency_drift_reference=:first_navigators` is `:first_freqdrift_readouts`. Julia shows these deprecation
  warnings only when started with `--depwarn=yes`.
- **Julia 1.10 or newer.**
