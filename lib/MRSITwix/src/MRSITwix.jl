"""
    MRSITwix

Reads raw twix files (VD/VE) for MRSI: `read_scan_info`, `convert_to_mrd`, `read_twix_protocol`,
`quantification_protocol`, and the filename methods of the MRSI reconstruction entry points.
"""
module MRSITwix

using MRSI
using MRSI: CIRCLE_SCANS, Readout, SCAN_PARAMETERS, SCAN_TYPES, STATED_KSPACE_WINDOWS, ScanInfo,
    calculate_n_circles_per_part, circles_per_part, gyromagnetic_ratio, max_n_circles, measurement_info,
    protocol_kspace_window, write_mrd
import MRSI: channel_mixing_matrix, coil_combine_weights, get_n_points_on_circle, read_samples, reconstruct,
    reconstruct_deuterium, reconstruct_online, reconstruct_like_MATLAB_full, reconstruct_uncombined, replay_input

include("headers.jl")
include("read_headers.jl")
include("read_twix_protocol.jl")
include("scaninfo.jl")
include("entry_points.jl")
include("quantification_protocol.jl")

export read_scan_info, convert_to_mrd, read_twix_protocol, quantification_protocol

end
