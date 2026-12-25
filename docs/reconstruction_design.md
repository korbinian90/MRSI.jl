# One incremental reconstruction

Design of the reconstruction core that offline reconstruction, the scanner (FIRE) and the container share.

## Goals

- **One implementation.** A raw file, an MRD file and an MRD stream are reconstructed by the same code, so a stream
  gives what its file gives, by construction rather than by a comparison afterwards.
- **Work as the data arrives.** Each circle is transformed once all its ADCs are in. Only the last steps of a
  repetition (transform along z, coil combination, zero fill) wait for its end. A repetition is handed over once,
  and what is handed over is final.
- **One pipeline for every nucleus.** 1H, 2H and 31P take the same steps; what differs comes from the protocol (and
  the caller), as settings.
- **Lean.** Every special case states its reason at the branch; code that only one caller needs has to justify itself.

## Today

`reconstruct_online` (1H) and `reconstruct_deuterium` (other nuclei) are two loops over the same per-circle step, with
different defaults. Both first build the measurement info from all readouts, then reconstruct one repetition after
the other. The stream reconstruction is a third path: it guesses the measurement info from the readouts so far,
transforms circles early, and at the end checks whether the guess matched the whole measurement, recomputing what
did not.

## Layers

1. **Readers** turn a raw file, an MRD file or an MRD stream into parameters and readouts in acquisition order
   (`docs/acquisition_schema.md`). Repairs that need the whole file (headers of older builds) belong here; streams
   come from current builds.
2. **Setup**, at the first readout after the noise and prescan readouts: the options (the caller's over the
   protocol's), the noise decorrelation and coil compression matrix, the drift estimator, the prescan images and the
   prescan coil reference. Everything later is decided from these and the readouts so far.
3. **Core**: `push!(r, readout)` for each readout in order, then `finish!(r)`.

| Event | Step (existing function) |
|---|---|
| drift readout | its estimate; each ADC takes the drift readouts before it (`get_frequency_drift_for_adc`) |
| a circle of the MRSI or reference scan holds all its ADCs | per-circle step (`reconstruct(::Circle)`), added into its repetition's volume, by partition or, density weighted, by kz; with drift correction, the circles wait for the first drift readout (or their repetition's end), so all of them take the drift as in a file |
| first readout of the next repetition | transform along z (FFT, or the non-uniform DFT when density weighted), coil combination, zero fill; the values go to `on_result` |
| `finish!` | the last repetition by the rule of `apply_incomplete_repetition!` (kept, zero-filled or dropped), steps over all repetitions (denoising), provenance |

The transforms run in a worker task, so reading never waits for them. Circles of an older build without TI counts
cannot tell when they are complete; they are judged at the end of their repetition. ADCs past those a circle needs
are not read, and an average the protocol does not state is an error.

The core and its caller share no state that changes: a stream's measurement grows as it arrives, so its caller makes
a new measurement info at the first readout of a scan or a repetition (headers so far, the setup's parameters) and
hands it to the core (`update!`), which passes it to the worker in order with the circles. The tail of a repetition
thus sees all circles before it, as the coil reference from the prescan needs. With `online=false` the radii come from
the headers of the whole measurement, so a stream is then reconstructed at its end.

4. **Callers** are loops around the core:
   - `reconstruct_online(info)`: setup, `push!` of every readout of the file, `finish!`;
   - `reconstruct_stream(io; on_result)`: the same over the stream, `on_result(key, i, value)` once per value.

`on_result` gets the prescan images after the setup, then per repetition `:reference_uncombined`, `:reference` and
`:mrsi`. An error in `on_result` ends the reconstruction; what a lost connection means is the caller's decision. With
denoising, which works on all repetitions together, the repetitions come at the end. With `collect=false` the core keeps no
value that `on_result` got, so the memory does not grow with the repetitions.

## One pipeline for every nucleus

The two entry points differ today only in defaults. Each becomes one rule:

| | `reconstruct_online` today | `reconstruct_deuterium` today | one rule |
|---|---|---|---|
| transform along z | FFT; density-weighted scans refused | non-uniform DFT when density weighted | from the protocol, every nucleus |
| channels | combined with the reference scan or prescan; one channel passed on as it is | kept, also a single one | as `reconstruct_online` |
| frequency offset correction | the protocol's switch | always | the protocol's switch |
| frequency drift correction | the protocol's switch, with drift readouts | never | the protocol's switch, with drift readouts |
| denoising | none | optional, all repetitions together | optional, every nucleus |
| prescan and reference images | returned | not returned | returned when acquired |
| provenance record | online | deuterium | one |

## Numerical identity

The core adds the circles of a repetition in the order they arrive; the batch adds them sorted by partition and
circle. Where the scanner acquires in that order, the results are bit-identical; otherwise sums differ in rounding.
Circles judged at the end of their repetition (no TI counts) are taken in that sorted order.
The check: every corpus file reconstructed before and after in `ComplexF64`, maximum relative difference reported per
output (expected at the level of the floating-point rounding), and stream against file bit-identical.

## Steps

1. The core, with `reconstruct_online`, `reconstruct_deuterium` (as its defaults, output unchanged) and
   `reconstruct_stream` on it. Removed: the stream's early work and its end checks, `EarlyResults`, the repetition
   loops of both entry points.
2. One pipeline: the rules above, `reconstruct_deuterium` a deprecated alias for one release (with its former
   defaults, so its output stays), one provenance record; the 2H route of MRSIdeepFIRE moves to `reconstruct_online`.
   The z transform is decided by the volume (`reconstruct(::ScanInfo)`: the DFT over the measured kz for a
   density-weighted one), so every caller of the core takes density-weighted scans.
3. The other entry points (`reconstruct`, `reconstruct_like_MATLAB_full`, `reconstruct_uncombined`) keep their loops
   over the circles of a whole file (`sort_into_circles`), with the per-circle step and the repetition tail
   (`reconstruct_repetition`) shared with the core. They follow the file's rules, which see all its headers
   (`apply_incomplete_repetition!`): pushing a file's readouts into the core would apply a stream's rules and change
   their output on incomplete files, for no gain.
