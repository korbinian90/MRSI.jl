# Acquisition schema

MRSI.jl reconstructs a measurement from vendor-neutral inputs: a set of named measurement parameters and one record
per acquired readout. An MRD stream (the ISMRMRD streaming format) carries both: the parameters as user parameters
of the header XML, each readout as an acquisition. `MRSI.read_mrd` reads such a stream, `MRSI.write_mrd` writes one.
The table in code is `MRSI.SCHEMA_PARAMETERS`; a test checks that this document lists the same parameter names.

## Stream

- Messages as the MRD streaming format defines them: the header XML (id 3), acquisitions (id 1008), close (id 4).
  Configuration, text, image and waveform messages are skipped.
- The header comes before the first acquisition.
- Readouts are in acquisition order: the order of the stream is the time order (the frequency drift correction
  assigns each readout the drift readouts that precede it).
- The measurement ended regularly when its last acquisition carries the flag LAST_IN_MEASUREMENT (25). A stream
  that ends without it was stopped or cut; an incomplete last repetition is then dropped.

## Per readout (acquisition header)

Counters are 0-based in the stream. Fields not listed are not read.

| meaning | field | note |
|---|---|---|
| scan type | `flags` | NOISE_MEASUREMENT (19) noise; PARALLEL_CALIBRATION (20) reference scan for coil combination and water; PARALLEL_CALIBRATION_AND_IMAGING (21) prescan; PHASECORR_DATA (24) drift readout; none of these: MRSI readout |
| ignored readout | `flags` | NAVIGATION_DATA (23), HPFEEDBACK (26), DUMMYSCAN (27), RTFEEDBACK (28), SURFACECOILCORRECTIONSCAN (29), PHASE_STABILIZATION_REFERENCE (30), PHASE_STABILIZATION (31) |
| circle | `idx.kspace_encode_step_1` | rings counted from the centre |
| partition (signed, 0 = centre) | `idx.segment` | two's complement in the unsigned field |
| average | `idx.set` | |
| repetition | `idx.repetition` | |
| readout index within one circle, temporal interleave and average | `idx.user[0]` | |
| temporal interleave | `idx.user[1]` | |
| start point of the circle, x and y | `user_int[0..3]` | x integer part, x fraction in 1e-4, y integer part, y fraction in 1e-4; signed 16 bit, read from the low 16 bits (a scanner stream carries them unsigned) |
| points per revolution | `user_int[5]` | before readout oversampling |
| temporal interleaves of the circle | `user_float[0]` | integer valued |
| kz of a density-weighted circle | `user_float[1..3]` | sign (1 negative), integer part, fraction in 1e-4, in partitions; integer valued |
| samples, channels | `number_of_samples`, `active_channels` | samples as complex float32, channel by channel |
| acquisition order | `scan_counter` | written, not read: the stream order counts |
| slab geometry | `position`, `read_dir`, `phase_dir`, `slice_dir` | see below; written to every readout, read from the first |

### Slab geometry

The MRD fields in patient coordinates (LPS, mm): `position` is the slab centre, `read_dir`, `phase_dir` and
`slice_dir` the unit directions of the slab. They give the slab orientation including its in-plane rotation. The
reconstructed volume's first axis runs along `-read_dir`, its second along `phase_dir`, its third along `slice_dir`;
the slab centre is the centre of the volume. The fields are float32: a stream reconstructs as its raw file within the
float32 rounding of the geometry, identically where the geometry is a float32 value.

## Header parameters

User parameters of the header XML (`userParameterLong`, `userParameterDouble`, `userParameterString`), all required
unless marked optional. A boolean is a long 0 or 1. Doubles are written so that they read back to the same value.

| name | type | unit | meaning |
|---|---|---|---|
| `mrsi_schema_version` | long | | version of this schema, 1 |
| `mrsi_grid` | long | | in-plane grid of the MRSI and reference readouts (square), twice the outermost circle |
| `mrsi_partitions` | long | | partitions of the MRSI and reference readouts, 1 for 2D |
| `mrsi_fid_points` | long | | FID points of the MRSI readouts |
| `mrsi_fid_dwell_ns` | double | ns | FID dwell of the MRSI readouts |
| `mrsi_reference_fid_points` | long | | FID points of the reference readouts; 0 when no reference scan is expected |
| `mrsi_reference_fid_dwell_ns` | double | ns | FID dwell of the reference readouts |
| `mrsi_prescan_grid` | long | | in-plane grid of the prescan readouts; 0 without prescan |
| `mrsi_prescan_partitions` | long | | partitions of the prescan readouts; 0 without prescan |
| `mrsi_prescan_fid_points` | long | | FID points of the prescan readouts; 0 without prescan |
| `mrsi_prescan_fid_dwell_ns` | double | ns | FID dwell of the prescan readouts; 0 without prescan |
| `mrsi_readout_oversampling` | double | | readout oversampling; points per revolution times this are the samples of one revolution |
| `mrsi_fov_readout_mm` | double | mm | field of view along the readout direction |
| `mrsi_fov_phase_mm` | double | mm | field of view along the phase direction |
| `mrsi_fov_slice_mm` | double | mm | slab thickness |
| `mrsi_channels` | long | | receive channels |
| `mrsi_phase_encoding_lines` | long | | optional: phase encoding lines of the protocol, informational |
| `mrsi_larmor_frequency_hz` | long | Hz | Larmor frequency of the measured nucleus |
| `mrsi_nominal_b0_t` | double | T | nominal field strength; with the Larmor frequency it gives the nucleus |
| `mrsi_averages` | long | | averages the protocol states |
| `mrsi_vector_size` | long | | spectral points of the reconstruction |
| `mrsi_compressed_coils` | long | | channels to compress to; 0 for no compression |
| `mrsi_circles` | long | | optional: circles the protocol states; needed for equidistant sampling and with a stated k-space window |
| `mrsi_density` | long | | 0 density weighted, 1 equidistant |
| `mrsi_combine_mode` | long | | coil combination: 0 auto, 1 combine, 2 no combination, 3 prescan reference |
| `mrsi_kspace_window` | long | | optional: k-space window the protocol states: 1 none, 2 Hamming, 3 Hann |
| `mrsi_uncombined_images` | long | | uncombined channel images are requested |
| `mrsi_frequency_offset_correction` | long | | the protocol asks for the frequency offset correction |
| `mrsi_frequency_drift_correction` | long | | the protocol asks for the frequency drift correction |
| `mrsi_gradient_delay_correction` | long | | the protocol asks for the gradient delay correction |
| `mrsi_freqdrift_dwell_ns` | long | ns | optional: dwell of the frequency-drift readouts; needed for the drift correction |
| `mrsi_noise_dwell_ns` | long | ns | optional: dwell of the noise readouts; needed for the noise spectrum axis |
| `mrsi_echo_time_ms` | double | ms | optional: echo time of the protocol |
| `mrsi_repetition_time_ms` | double | ms | optional: repetition time of the protocol |
| `mrsi_flip_angle_deg` | double | deg | optional: excitation flip angle of the protocol |
| `mrsi_sequence_name` | string | | optional: sequence name, informational |
| `mrsi_corrections` | string | | optional: corrections the converter applied, one line `<scan>: <description>` each; scans `mrsi`, `reference`, `prescan`, `noise`, `freqdrift` |

The header around the user parameters is the smallest one the MRD schema allows: the proton resonance frequency of
the nominal field, one encoding with the grid and field of view, trajectory `other`.

## Versioning

`mrsi_schema_version` is the version of this document. Adding an optional parameter or an ignored flag keeps the
version. Any other change (a new required parameter, a changed meaning, unit or field) raises it. The reader accepts
only the version it implements and names both versions when they differ.
