# Foundation ONNX int8 dynamic quantization experiment

Date: 2026-12-19

## Artifact

The artifact was generated with `crates/onnx-infer/scripts/quantize_foundation_dynamic.py` using ONNX Runtime dynamic quantization, `QInt8`, `per_channel=True`, and `op_types_to_quantize=["MatMul", "Gemm"]`. Activations remain floating point. The original artifact was not modified.

- Original: `/home/singjc/.jcode/scratch/slim_release/redeem-foundation-v0.1.3-distill-l2p32s-onnx`
- Quantized: `/home/singjc/.jcode/scratch/foundation-quant-int8`
- Total directory size: 29M original vs 17M quantized
- `model.onnx`: 28,521,657 bytes original vs 16,561,383 bytes quantized

## Accuracy gate

The paired cohort used 11,647 precursors and the existing `score_ms2_pilot.py` gate, with original predictions as reference. All gates passed:

- MS2 mean observed-cosine: 0.8976741478 original, 0.8974801613 quantized, drop **0.0001939865** (limit 0.002)
- RT raw MAE: 3.1778384028 original, 3.2117275711 quantized, increase **0.0338891682** (limit 0.05)
- CCS MAE: 11.3198858813 original, 11.4039057808 quantized, increase **0.0840198996** (limit 0.2)

**Accuracy gate: PASS.** The raw gate output is `quant_accuracy.json` in `/home/singjc/.jcode/scratch/foundation-quant-cohort-20261219`.

## CPU timing

Both models were run in the same release cohort command with batch size 32 and configurations `1x1,8x1`.

| Configuration | Original seconds | Quantized seconds | Original pep/s | Quantized pep/s | Speedup |
|---|---:|---:|---:|---:|---:|
| 1x1 | 39.566 | 30.139 | 294.4 | 386.4 | **1.3128x** |
| 8x1 | 19.538 | 14.779 | 596.1 | 788.1 | **1.3220x** |

These are measured end-to-end `rt+ccs+ms2` cohort timings, not extrapolations. The quantized model was faster in both tested configurations and passed the accuracy gate.
