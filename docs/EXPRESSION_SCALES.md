# Expression scales and raw counts

A dataset describes the active expression matrix and the original count source.
10x MEX and Cell Ranger HDF5 readers declare counts using the format and
encoded data type. Integer input preserves exact `u64` values aligned to CSC
positions. A floating-point matrix declared as raw real counts stays
floating-point, even when every value looks integral.

| Active scale | Count QC and normalization | Fold change |
| --- | --- | --- |
| Raw integer counts | Yes | Linear |
| Raw real counts | Yes | Linear |
| Library-size normalized | No | Linear |
| Log1p normalized | No | Back-transform using the declared logarithm base |
| Other transformed | No | Unsupported |
| Unknown | No | Unsupported |

Pipeline normalization divides by the cell library size, multiplies by the
scale factor and applies natural log1p. It records that transformation only on
success. If a stored value would underflow to zero, normalization rejects the
result and the original matrix and counts stay available. A later normalization
or count QC call rejects the transformed active
matrix. External normalized data can declare an unknown scale factor when it
is unavailable. Any declared factor must be finite and positive, and log1p bases
must be finite and greater than one.

`Dataset::raw_counts` borrows the exact integer buffer or the active raw real
values. Following normalization in the QC pipeline, `QcResult::raw_counts`
also exposes any retained filtered real counts. Both APIs use the filtered
matrix's structure. When retention is disabled, provenance still describes the
original input encoding and the raw values become unavailable. An exact-count
consumer must require the integer variant and must not reinterpret the rounded
floating-point expression as counts.
