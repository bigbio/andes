struct Query {
    double mz;
    double tol;
    float intensity;
    unsigned first_bin;
    unsigned last_bin;
    unsigned pad;
};
struct Span {
    unsigned lo;
    unsigned hi;
    unsigned blk_lo;
    unsigned blk_hi;
};
struct Desc {
    unsigned query_off;
    unsigned n_queries;
    unsigned span_off;
    unsigned n_spans;
    unsigned part_off;
    unsigned n_parts;
    unsigned id_lo;
    unsigned width;
    unsigned min_matched;
    unsigned pad;
};
struct Hit {
    unsigned spec;
    unsigned id;
    unsigned count;
    float intensity;
};

#define PART_BITS 12
#define PART_LEN (1u << PART_BITS)

extern "C" __global__ void vote_kernel(
    const unsigned long long* bin_start,
    const unsigned* block_off,
    const unsigned* ids,
    const float* mzs,
    unsigned row_len,
    const Desc* descs,
    const Query* queries,
    const Span* spans,
    const unsigned* part_ids,
    Hit* out,
    unsigned* out_n,
    unsigned cap)
{
    const Desc d = descs[blockIdx.y];
    if (blockIdx.x >= d.n_parts) return;
    const unsigned part_lo = part_ids[d.part_off + blockIdx.x] << PART_BITS;
    if (part_lo >= d.width) return;
    const unsigned part_hi = min(d.width, part_lo + PART_LEN);
    const unsigned a_lo = d.id_lo + part_lo;
    const unsigned a_hi = d.id_lo + part_hi;

    __shared__ unsigned cnt[PART_LEN];
    __shared__ float sum[PART_LEN];
    for (unsigned i = threadIdx.x; i < PART_LEN; i += blockDim.x) {
        cnt[i] = 0;
        sum[i] = 0.0f;
    }
    __syncthreads();

    for (unsigned qi = 0; qi < d.n_queries; ++qi) {
        const Query q = queries[d.query_off + qi];
        for (unsigned bb = q.first_bin; bb <= q.last_bin; ++bb) {
            const unsigned long long base = bin_start[bb];
            const unsigned* row = block_off + (unsigned long long)bb * row_len;
            for (unsigned si = 0; si < d.n_spans; ++si) {
                const Span sp = spans[d.span_off + si];
                const unsigned lo = max(sp.lo, a_lo);
                const unsigned hi = min(sp.hi, a_hi);
                if (lo >= hi) continue;
                const unsigned long long seg_begin = base + row[sp.blk_lo];
                const unsigned long long seg_end = base + row[sp.blk_hi + 1];
                unsigned long long l = seg_begin, r = seg_end;
                while (l < r) {
                    const unsigned long long m = l + ((r - l) >> 1);
                    if (ids[m] < lo) l = m + 1; else r = m;
                }
                for (unsigned long long s = l + threadIdx.x; s < seg_end; s += blockDim.x) {
                    const unsigned id = ids[s];
                    if (id >= hi) break;
                    if (fabs((double)mzs[s] - q.mz) <= q.tol) {
                        atomicAdd(&cnt[id - a_lo], 1u);
                        atomicAdd(&sum[id - a_lo], q.intensity);
                    }
                }
            }
        }
        __syncthreads();
    }

    for (unsigned i = threadIdx.x; i < part_hi - part_lo; i += blockDim.x) {
        const unsigned c = cnt[i];
        if (c > 0 && c >= d.min_matched) {
            const unsigned at = atomicAdd(out_n, 1u);
            if (at < cap) {
                Hit h;
                h.spec = blockIdx.y;
                h.id = a_lo + i;
                h.count = c;
                h.intensity = sum[i];
                out[at] = h;
            }
        }
    }
}
