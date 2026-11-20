# The acquisition schema: what an MRD stream carries for `measurement_info`, see docs/acquisition_schema.md.

const SCHEMA_VERSION = 1

# Header parameters, written as MRD user parameters. `key` is the parameter `measurement_info` takes; an absent
# optional parameter is `nothing`. Bool is written as a long 0/1, a Vector{Float64} as three doubles `<name>_1..3`.
const SCHEMA_PARAMETERS = (
    (key=:schema_version, name="mrsi_schema_version", type=Int, unit="", required=true,
     meaning="version of this schema"),
    (key=:n_frequency, name="mrsi_grid", type=Int, unit="", required=true,
     meaning="in-plane grid of the MRSI and reference readouts (square), twice the outermost circle"),
    (key=:n_part, name="mrsi_partitions", type=Int, unit="", required=true,
     meaning="partitions of the MRSI and reference readouts, 1 for 2D"),
    (key=:n_fid, name="mrsi_fid_points", type=Int, unit="", required=true,
     meaning="FID points of the MRSI readouts"),
    (key=:dwelltime, name="mrsi_fid_dwell_ns", type=Float64, unit="ns", required=true,
     meaning="FID dwell of the MRSI readouts"),
    (key=:reference_n_fid, name="mrsi_reference_fid_points", type=Int, unit="", required=true,
     meaning="FID points of the reference readouts; 0 when no reference scan is expected"),
    (key=:reference_dwelltime, name="mrsi_reference_fid_dwell_ns", type=Float64, unit="ns", required=true,
     meaning="FID dwell of the reference readouts"),
    (key=:prescan_n_frequency, name="mrsi_prescan_grid", type=Int, unit="", required=true,
     meaning="in-plane grid of the prescan readouts; 0 without prescan"),
    (key=:prescan_n_part, name="mrsi_prescan_partitions", type=Int, unit="", required=true,
     meaning="partitions of the prescan readouts; 0 without prescan"),
    (key=:prescan_n_fid, name="mrsi_prescan_fid_points", type=Int, unit="", required=true,
     meaning="FID points of the prescan readouts; 0 without prescan"),
    (key=:prescan_dwelltime, name="mrsi_prescan_fid_dwell_ns", type=Float64, unit="ns", required=true,
     meaning="FID dwell of the prescan readouts; 0 without prescan"),
    (key=:oversampling_factor, name="mrsi_readout_oversampling", type=Float64, unit="", required=true,
     meaning="readout oversampling; points per revolution times this are the samples of one revolution"),
    (key=:fov_readout, name="mrsi_fov_readout_mm", type=Float64, unit="mm", required=true,
     meaning="field of view along the readout direction"),
    (key=:fov_phase, name="mrsi_fov_phase_mm", type=Float64, unit="mm", required=true,
     meaning="field of view along the phase direction"),
    (key=:fov_slice, name="mrsi_fov_slice_mm", type=Float64, unit="mm", required=true,
     meaning="slab thickness"),
    (key=:n_channels, name="mrsi_channels", type=Int, unit="", required=true,
     meaning="receive channels"),
    (key=:n_phase_encoding, name="mrsi_phase_encoding_lines", type=Int, unit="", required=false,
     meaning="phase encoding lines of the protocol, informational"),
    (key=:position, name="mrsi_position", type=Vector{Float64}, unit="mm", required=true,
     meaning="slab centre in patient coordinates, ordered (coronal, sagittal, transversal)"),
    (key=:slice_normal, name="mrsi_slice_normal", type=Vector{Float64}, unit="", required=true,
     meaning="slab normal, ordered (coronal, sagittal, transversal)"),
    (key=:in_plane_rotation, name="mrsi_in_plane_rotation", type=Float64, unit="rad", required=true,
     meaning="in-plane rotation of the slab"),
    (key=:larmor_frequency, name="mrsi_larmor_frequency_hz", type=Int, unit="Hz", required=true,
     meaning="Larmor frequency of the measured nucleus"),
    (key=:nominal_b0, name="mrsi_nominal_b0_t", type=Float64, unit="T", required=true,
     meaning="nominal field strength; with the Larmor frequency it gives the nucleus"),
    (key=:n_averages, name="mrsi_averages", type=Int, unit="", required=true,
     meaning="averages the protocol states"),
    (key=:vec_size, name="mrsi_vector_size", type=Int, unit="", required=true,
     meaning="spectral points of the reconstruction"),
    (key=:n_compressed_coils, name="mrsi_compressed_coils", type=Int, unit="", required=true,
     meaning="channels to compress to; 0 for no compression"),
    (key=:protocol_n_circles, name="mrsi_circles", type=Int, unit="", required=false,
     meaning="circles the protocol states; needed for equidistant sampling and with a stated k-space window"),
    (key=:density_selection, name="mrsi_density", type=Int, unit="", required=true,
     meaning="0 density weighted, 1 equidistant"),
    (key=:coil_combine_setting, name="mrsi_combine_mode", type=Int, unit="", required=true,
     meaning="coil combination: 0 auto, 1 combine, 2 no combination, 3 prescan reference"),
    (key=:protocol_kspace_window, name="mrsi_kspace_window", type=Symbol, unit="", required=false,
     meaning="k-space window the protocol states: 1 none, 2 Hamming, 3 Hann"),
    (key=:uncombined_images, name="mrsi_uncombined_images", type=Bool, unit="", required=true,
     meaning="uncombined channel images are requested"),
    (key=:protocol_do_freq_offset_correction, name="mrsi_frequency_offset_correction", type=Bool, unit="",
     required=true, meaning="the protocol asks for the frequency offset correction"),
    (key=:protocol_do_freq_drift_correction, name="mrsi_frequency_drift_correction", type=Bool, unit="",
     required=true, meaning="the protocol asks for the frequency drift correction"),
    (key=:protocol_do_grad_delay_correction, name="mrsi_gradient_delay_correction", type=Bool, unit="",
     required=true, meaning="the protocol asks for the gradient delay correction"),
    (key=:navigator_dwelltime, name="mrsi_navigator_dwell_ns", type=Int, unit="ns", required=false,
     meaning="dwell of the drift navigator readouts; needed for the drift correction"),
    (key=:noise_dwelltime, name="mrsi_noise_dwell_ns", type=Int, unit="ns", required=false,
     meaning="dwell of the noise readouts; needed for the noise spectrum axis"),
    (key=:sequence_file_name, name="mrsi_sequence_name", type=String, unit="", required=false,
     meaning="sequence name, informational"),
    (key=:corrections, name="mrsi_corrections", type=Dict{Symbol,Vector{String}}, unit="", required=false,
     meaning="corrections the converter applied, one line `<scan>: <description>` each"),
)

# The scan types by their flag in the acquisition header; a readout with none of them is an MRSI readout
const SCAN_FLAGS = (:NOISADJSCAN => 19, :PATREFANDIMASCAN => 21, :PATREFSCAN => 20, :PHASCOR => 24)
const LAST_IN_MEASUREMENT = 25
# readouts flagged as one of these are not part of the measurement
const IGNORED_FLAGS = (23, 26, 27, 28, 29, 30, 31)

# Scan names in `mrsi_corrections`
const SCAN_NAMES = (:ONLINE => "mrsi", :PATREFSCAN => "reference", :PATREFANDIMASCAN => "prescan",
                    :NOISADJSCAN => "noise", :PHASCOR => "navigator")

"""
    readout_counters(r::Readout)

The encoding counters and user values of the acquisition header that carry `r`, 0-based where MRD counts from 0.
"""
readout_counters(r::Readout) = (
    flags=type_flags(r.type),
    kspace_encode_step_1=r.circle - 1,
    segment=reinterpret(UInt16, Int16(r.partition)),
    set=r.average - 1,
    repetition=r.repetition - 1,
    idx_user=(r.adc - 1, r.TI - 1, 0, 0, 0, 0, 0, 0),
    user_int=(r.kstart..., 0, r.points_per_revolution, 0, 0),
    user_float=(r.n_TI, r.kz..., 0, 0, 0, 0),
)

type_flags(type) = type === :ONLINE ? UInt64(0) : UInt64(1) << (Dict(SCAN_FLAGS)[type] - 1)
flag_set(flags, bit) = flags & (UInt64(1) << (bit - 1)) != 0

# The scan type of an acquisition header, `nothing` for a readout outside the measurement
function scan_type(flags)
    any(bit -> flag_set(flags, bit), IGNORED_FLAGS) && return nothing
    for (type, bit) in SCAN_FLAGS
        flag_set(flags, bit) && return type
    end
    return :ONLINE
end

"""
    acquisition_readout(h, order, data)

The readout an acquisition header `h` (see `read_acquisition_header`) carries, `nothing` for one outside the measurement.
"""
function acquisition_readout(h, order, data)
    type = scan_type(h.flags)
    isnothing(type) && return nothing
    integer(x) = (isinteger(x) || error("acquisition $order: user value $x is no integer"); Int(x))
    return Readout(; type, order, circle=h.kspace_encode_step_1 + 1, partition=Int(reinterpret(Int16, h.segment)),
                   average=h.set + 1, repetition=h.repetition + 1, adc=h.idx_user[1] + 1, TI=h.idx_user[2] + 1,
                   n_samples=h.number_of_samples, n_channels=h.active_channels, n_TI=integer(h.user_float[1]),
                   points_per_revolution=h.user_int[6], kstart=Tuple(Int.(h.user_int[1:4])),
                   kz=Tuple(integer.(h.user_float[2:4])), data)
end
