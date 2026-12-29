/**
 * Compute the distance/displacement  between pairs of atoms in every frame
 * of xyz.
 *
 * Two versions of this function can be compiled, one of which takes an extra
 * `box_matrix` argument that uses the minimum image convention and periodic
 * boundary conditions.
 *
 * Parameters
 * ----------
 * xyz : array, shape=(n_frames, n_atoms, 3)
 *     Cartesian coordinates of the atoms in every frame, in contiguous C order.
 * pairs : array, shape=(n_pairs, 2)
 *     The specific pairs of atoms whose distance you want to compute. A 2d
 *     array of pairs, in C order.
 * box_matrix : array, shape=(n_frames, 3, 3)
 *     The box matrix for a each frame in the trajectory, in contiguous C
 * distance_out : array, shape=(n_frames, n_pairs), optional
 *     Array where the distances between pairs will be stored, in contiguous
 *     C order. If NULL is passed in, this return value will not be saved
 * displacement_out : array, shaoe=(n_frames, n_pairs, 3), optional
 *     An optional return value: if you'd also like to save the displacement
 *     vectors between the pairs, you can pass a pointer here. If
 *     displacement_out is NULL, then this variable will not be saved back
 *     to memory.
 *
 * All of the arrays are assumed to be contiguous. This code will
 * segfault if they're not.
 */

#ifdef COMPILE_WITH_PERIODIC_BOUNDARY_CONDITIONS
void dist_mic(const float* xyz, const int* pairs, const float* box_matrix,
              float* distance_out, float* displacement_out,
              const int n_frames, const int n_atoms, const int n_pairs)

#else
void dist(const float* xyz, const int* pairs, float* distance_out,
         float* displacement_out, const int n_frames, const int n_atoms,
         const int n_pairs)
#endif
{
    bool store_displacement = (displacement_out != NULL);
    bool store_distance = (distance_out != NULL);
    for (int i = 0; i < n_frames; i++) {
        // Load the periodic box vectors.

#ifdef COMPILE_WITH_PERIODIC_BOUNDARY_CONDITIONS
        fvec4 box_size(box_matrix[0], box_matrix[4], box_matrix[8], 0);
        fvec4 inv_box_size(1.0f/box_matrix[0], 1.0f/box_matrix[4], 1.0f/box_matrix[8], 0);
#endif
        for (int j = 0; j < n_pairs; j++) {
            // Compute the displacement.
            int offset1 = 3*pairs[2*j + 0];
            fvec4 pos1(xyz[offset1], xyz[offset1+1], xyz[offset1+2], 0);
            int offset2 = 3*pairs[2*j + 1];
            fvec4 pos2(xyz[offset2], xyz[offset2+1], xyz[offset2+2], 0);
            fvec4 r12 = pos2-pos1;
#ifdef COMPILE_WITH_PERIODIC_BOUNDARY_CONDITIONS
            r12 -= round(r12*inv_box_size)*box_size;
#endif

            // Store results.

            if (store_displacement) {
                float temp[4];
                r12.store(temp);
                *displacement_out = temp[0];
                displacement_out++;
                *displacement_out = temp[1];
                displacement_out++;
                *displacement_out = temp[2];
                displacement_out++;
            }
            if (store_distance) {
                *distance_out = sqrtf(dot3(r12, r12));
                distance_out++;
            }
        }

        // Advance to the next frame.

        xyz += n_atoms*3;
#ifdef COMPILE_WITH_PERIODIC_BOUNDARY_CONDITIONS
        box_matrix += 9;
#endif
    }
}

/**
 * Compute the distance/displacement between pairs of atoms at t=0 and t=t for every frame
 * of xyz.
 *
 * Two versions of this function can be compiled, one of which takes an extra
 * `box_matrix` argument that uses the minimum image convention and periodic
 * boundary conditions.
 *
 * Parameters
 * ----------
 * xyz : array, shape=(n_frames, n_atoms, 3)
 *     Cartesian coordinates of the atoms in every frame, in contiguous C order.
 * pairs : array, shape=(n_pairs, 2)
 *     The specific pairs of atoms whose distance you want to compute. A 2d
 *     array of pairs, in C order. The first atom in each pair will be considered at time
 * times : array, shape=(n_times, 2)
 *     The pairs of times whose distances are to be compared. A 2d array of
 *     times, in C order. This much match the `pairs` argument, i.e. for each
 *     pair of times and pairs, the comparison will bet made between the first
 *     atom at the first time and the second atom at the second time.
 * box_matrix : array, shape=(n_frames, 3, 3)
 *     The box matrix for a each frame in the trajectory, in contiguous C
 * distance_out : array, shape=(n_frames, n_pairs), optional
 *     Array where the distances between pairs will be stored, in contiguous
 *     C order. If NULL is passed in, this return value will not be saved
 * displacement_out : array, shaoe=(n_frames, n_pairs, 3), optional
 *     An optional return value: if you'd also like to save the displacement
 *     vectors between the pairs, you can pass a pointer here. If
 *     displacement_out is NULL, then this variable will not be saved back
 *     to memory.
 *
 * All of the arrays are assumed to be contiguous. This code will
 * segfault if they're not.
 */

#ifdef COMPILE_WITH_PERIODIC_BOUNDARY_CONDITIONS
void dist_mic_t(const float* xyz, const int* pairs, const int* times,
                const float* box_matrix, float* distance_out,
                float* displacement_out, const int n_times, const int n_atoms,
                const int n_pairs)

#else
void dist_t(const float* xyz, const int* pairs, const int* times,
            float* distance_out, float* displacement_out, const int n_times,
            const int n_atoms, const int n_pairs)
#endif
{
    bool store_displacement = (displacement_out != NULL);
    bool store_distance = (distance_out != NULL);
    for (int i = 0; i < n_times; i++) {
#ifdef COMPILE_WITH_PERIODIC_BOUNDARY_CONDITIONS
        // Based on first index of time pair
        int box_offset = times[2*i + 0] * 9;
        box_matrix += box_offset;
        fvec4 box_size(box_matrix[0], box_matrix[4], box_matrix[8], 0);
        fvec4 inv_box_size(1.0f/box_matrix[0], 1.0f/box_matrix[4], 1.0f/box_matrix[8], 0);
#endif

        for (int j = 0; j < n_pairs; j++) {
            // Find where in xyz to find the appropriate coordinates
            int time_offset1 = times[2*i + 0] * n_atoms * 3;
            int time_offset2 = times[2*i + 1] * n_atoms * 3;
            int pair_offset1 = pairs[2*j + 0] * 3;
            int pair_offset2 = pairs[2*j + 1] * 3;
            int offset1 = time_offset1 + pair_offset1;
            int offset2 = time_offset2 + pair_offset2;
            fvec4 pos1(xyz[offset1], xyz[offset1+1], xyz[offset1+2], 0);
            fvec4 pos2(xyz[offset2], xyz[offset2+1], xyz[offset2+2], 0);
            fvec4 r12 = pos2-pos1;
#ifdef COMPILE_WITH_PERIODIC_BOUNDARY_CONDITIONS
            r12 -= round(r12*inv_box_size)*box_size;
#endif

            // Store results.

            if (store_displacement) {
                float temp[4];
                r12.store(temp);
                *displacement_out = temp[0];
                displacement_out++;
                *displacement_out = temp[1];
                displacement_out++;
                *displacement_out = temp[2];
                displacement_out++;
            }
            if (store_distance) {
                *distance_out = sqrtf(dot3(r12, r12));
                distance_out++;
            }
        }
// Reset box_matrix
#ifdef COMPILE_WITH_PERIODIC_BOUNDARY_CONDITIONS
        box_matrix -= box_offset;
#endif
    }
}

/**
 * Fused pairwise distance + histogramming kernel for RDF computation.
 * Processes 4 pairs simultaneously using portable fvec4 SIMD and branchless
 * 4-way privatized sink-bin histogramming with exact float32 edge thresholds,
 * avoiding materialization of the (n_frames, n_pairs) distance matrix.
 */
#ifdef COMPILE_WITH_PERIODIC_BOUNDARY_CONDITIONS
void dist_hist_mic(const float* xyz, const int* pairs, const float* box_matrix,
                   const int n_frames, const int n_atoms, const int n_pairs,
                   const double* bin_edges, const int n_bins, int64_t* hist)
#else
void dist_hist(const float* xyz, const int* pairs,
               const int n_frames, const int n_atoms, const int n_pairs,
               const double* bin_edges, const int n_bins, int64_t* hist)
#endif
{
    std::vector<float> edge_f_vec;
    float r_min_f, r_max_f;
    build_f32_edges(bin_edges, n_bins, edge_f_vec, r_min_f, r_max_f);
    const float* edge_f = edge_f_vec.data();
    const float inv_bw_f = (float)((double)n_bins / (bin_edges[n_bins] - bin_edges[0]));
    const fvec4 v_rmin(r_min_f), v_invbw(inv_bw_f), v_zero(0.0f), v_maxb((float)(n_bins - 1));
    const size_t frame_stride = (size_t)n_atoms * 3;
    const int n_pairs4 = n_pairs & ~3;
    const int stride_h = n_bins + 1;
    const bool privatize = (n_bins <= 2048);
    std::vector<int64_t> hist_buf(privatize ? 4 * stride_h : (n_bins + 4), 0);
    int64_t* h0 = hist_buf.data();
    int64_t* h1 = privatize ? (h0 + stride_h) : h0;
    int64_t* h2 = privatize ? (h0 + 2 * stride_h) : h0;
    int64_t* h3 = privatize ? (h0 + 3 * stride_h) : h0;

    const float r_max2_hi = (r_max_f >= 0.0f) ? (r_max_f * r_max_f * (1.0f + 1e-5f) + 1e-12f) : -1.0f;

    for (int i = 0; i < n_frames; i++) {
        const float* frame_xyz = xyz + (size_t)i * frame_stride;
#ifdef COMPILE_WITH_PERIODIC_BOUNDARY_CONDITIONS
        const float* bm = box_matrix + (size_t)i * 9;
        const float bx_s = bm[0], by_s = bm[4], bz_s = bm[8];
        const float ibx_s = 1.0f / bx_s, iby_s = 1.0f / by_s, ibz_s = 1.0f / bz_s;
        const fvec4 bx(bx_s), by(by_s), bz(bz_s);
        const fvec4 ibx(ibx_s), iby(iby_s), ibz(ibz_s);
        const bool sparse = (r_max_f >= 0.0f) && (4.2f * r_max_f * r_max_f * r_max_f < 0.12f * bx_s * by_s * bz_s);
#else
        const bool sparse = false;
#endif
        int j = 0;
        if (sparse) {
            for (; j < n_pairs4; j += 4) {
                const int o1_0 = 3 * pairs[2 * j + 0];
                const int o2_0 = 3 * pairs[2 * j + 1];
                const int o1_1 = 3 * pairs[2 * j + 2];
                const int o2_1 = 3 * pairs[2 * j + 3];
                const int o1_2 = 3 * pairs[2 * j + 4];
                const int o2_2 = 3 * pairs[2 * j + 5];
                const int o1_3 = 3 * pairs[2 * j + 6];
                const int o2_3 = 3 * pairs[2 * j + 7];

                fvec4 dx(frame_xyz[o2_0]     - frame_xyz[o1_0],
                         frame_xyz[o2_1]     - frame_xyz[o1_1],
                         frame_xyz[o2_2]     - frame_xyz[o1_2],
                         frame_xyz[o2_3]     - frame_xyz[o1_3]);
                fvec4 dy(frame_xyz[o2_0 + 1] - frame_xyz[o1_0 + 1],
                         frame_xyz[o2_1 + 1] - frame_xyz[o1_1 + 1],
                         frame_xyz[o2_2 + 1] - frame_xyz[o1_2 + 1],
                         frame_xyz[o2_3 + 1] - frame_xyz[o1_3 + 1]);
                fvec4 dz(frame_xyz[o2_0 + 2] - frame_xyz[o1_0 + 2],
                         frame_xyz[o2_1 + 2] - frame_xyz[o1_1 + 2],
                         frame_xyz[o2_2 + 2] - frame_xyz[o1_2 + 2],
                         frame_xyz[o2_3 + 2] - frame_xyz[o1_3 + 2]);

#ifdef COMPILE_WITH_PERIODIC_BOUNDARY_CONDITIONS
                dx -= round(dx * ibx) * bx;
                dy -= round(dy * iby) * by;
                dz -= round(dz * ibz) * bz;
#endif
                fvec4 r2 = dx * dx + dy * dy + dz * dz;
                float r2_arr[4];
                r2.store(r2_arr);
                if ((r2_arr[0] <= r_max2_hi) | (r2_arr[1] <= r_max2_hi) |
                    (r2_arr[2] <= r_max2_hi) | (r2_arr[3] <= r_max2_hi)) {
                    rdf_bin_dist4_f32(r2, v_rmin, v_invbw, v_zero, v_maxb, r_min_f, r_max_f, edge_f, n_bins, h0, h1, h2, h3);
                }
            }
        } else {
            for (; j < n_pairs4; j += 4) {
                const int o1_0 = 3 * pairs[2 * j + 0];
                const int o2_0 = 3 * pairs[2 * j + 1];
                const int o1_1 = 3 * pairs[2 * j + 2];
                const int o2_1 = 3 * pairs[2 * j + 3];
                const int o1_2 = 3 * pairs[2 * j + 4];
                const int o2_2 = 3 * pairs[2 * j + 5];
                const int o1_3 = 3 * pairs[2 * j + 6];
                const int o2_3 = 3 * pairs[2 * j + 7];

                fvec4 dx(frame_xyz[o2_0]     - frame_xyz[o1_0],
                         frame_xyz[o2_1]     - frame_xyz[o1_1],
                         frame_xyz[o2_2]     - frame_xyz[o1_2],
                         frame_xyz[o2_3]     - frame_xyz[o1_3]);
                fvec4 dy(frame_xyz[o2_0 + 1] - frame_xyz[o1_0 + 1],
                         frame_xyz[o2_1 + 1] - frame_xyz[o1_1 + 1],
                         frame_xyz[o2_2 + 1] - frame_xyz[o1_2 + 1],
                         frame_xyz[o2_3 + 1] - frame_xyz[o1_3 + 1]);
                fvec4 dz(frame_xyz[o2_0 + 2] - frame_xyz[o1_0 + 2],
                         frame_xyz[o2_1 + 2] - frame_xyz[o1_1 + 2],
                         frame_xyz[o2_2 + 2] - frame_xyz[o1_2 + 2],
                         frame_xyz[o2_3 + 2] - frame_xyz[o1_3 + 2]);

#ifdef COMPILE_WITH_PERIODIC_BOUNDARY_CONDITIONS
                dx -= round(dx * ibx) * bx;
                dy -= round(dy * iby) * by;
                dz -= round(dz * ibz) * bz;
#endif
                fvec4 r2 = dx * dx + dy * dy + dz * dz;
                rdf_bin_dist4_f32(r2, v_rmin, v_invbw, v_zero, v_maxb, r_min_f, r_max_f, edge_f, n_bins, h0, h1, h2, h3);
            }
        }
        for (; j < n_pairs; j++) {
            const int o1 = 3 * pairs[2 * j + 0];
            const int o2 = 3 * pairs[2 * j + 1];
            fvec4 pos1(frame_xyz[o1], frame_xyz[o1 + 1], frame_xyz[o1 + 2], 0);
            fvec4 pos2(frame_xyz[o2], frame_xyz[o2 + 1], frame_xyz[o2 + 2], 0);
            fvec4 r12 = pos2 - pos1;
#ifdef COMPILE_WITH_PERIODIC_BOUNDARY_CONDITIONS
            fvec4 box_size(bx_s, by_s, bz_s, 0);
            fvec4 inv_box_size(ibx_s, iby_s, ibz_s, 0);
            r12 -= round(r12 * inv_box_size) * box_size;
#endif
            rdf_bin_dist_f32(sqrtf(dot3(r12, r12)), r_min_f, r_max_f, inv_bw_f, edge_f, n_bins, h0);
        }
    }
    if (privatize) {
        for (int b = 0; b < n_bins; b++) {
            hist[b] += h0[b] + h1[b] + h2[b] + h3[b];
        }
    } else {
        for (int b = 0; b < n_bins; b++) {
            hist[b] += h0[b];
        }
    }
}

/**
 * Fused time-dependent pairwise distance + histogramming kernel for compute_rdf_t.
 */
#ifdef COMPILE_WITH_PERIODIC_BOUNDARY_CONDITIONS
void dist_hist_mic_t(const float* xyz, const int* pairs, const int* times,
                     const float* box_matrix,
                     const int n_times, const int n_atoms, const int n_pairs,
                     const double* bin_edges, const int n_bins, int64_t* hist)
#else
void dist_hist_t(const float* xyz, const int* pairs, const int* times,
                 const int n_times, const int n_atoms, const int n_pairs,
                 const double* bin_edges, const int n_bins, int64_t* hist)
#endif
{
    std::vector<float> edge_f_vec;
    float r_min_f, r_max_f;
    build_f32_edges(bin_edges, n_bins, edge_f_vec, r_min_f, r_max_f);
    const float* edge_f = edge_f_vec.data();
    const float inv_bw_f = (float)((double)n_bins / (bin_edges[n_bins] - bin_edges[0]));
    const fvec4 v_rmin(r_min_f), v_invbw(inv_bw_f), v_zero(0.0f), v_maxb((float)(n_bins - 1));
    const size_t frame_stride = (size_t)n_atoms * 3;
    const int n_pairs4 = n_pairs & ~3;
    const int stride_h = n_bins + 1;
    const bool privatize = (n_bins <= 2048);
    std::vector<int64_t> hist_buf(privatize ? 4 * stride_h : (n_bins + 4), 0);
    int64_t* h0 = hist_buf.data();
    int64_t* h1 = privatize ? (h0 + stride_h) : h0;
    int64_t* h2 = privatize ? (h0 + 2 * stride_h) : h0;
    int64_t* h3 = privatize ? (h0 + 3 * stride_h) : h0;

    for (int i = 0; i < n_times; i++) {
        const float* xyz1 = xyz + (size_t)times[2 * i + 0] * frame_stride;
        const float* xyz2 = xyz + (size_t)times[2 * i + 1] * frame_stride;
        int64_t* row_hist = hist + (size_t)i * (size_t)n_bins;
        std::fill(hist_buf.begin(), hist_buf.end(), 0);
#ifdef COMPILE_WITH_PERIODIC_BOUNDARY_CONDITIONS
        const float* bm = box_matrix + (size_t)times[2 * i + 0] * 9;
        const float bx_s = bm[0], by_s = bm[4], bz_s = bm[8];
        const float ibx_s = 1.0f / bx_s, iby_s = 1.0f / by_s, ibz_s = 1.0f / bz_s;
        const fvec4 bx(bx_s), by(by_s), bz(bz_s);
        const fvec4 ibx(ibx_s), iby(iby_s), ibz(ibz_s);
#endif
        int j = 0;
        for (; j < n_pairs4; j += 4) {
            const int o1_0 = 3 * pairs[2 * j + 0];
            const int o2_0 = 3 * pairs[2 * j + 1];
            const int o1_1 = 3 * pairs[2 * j + 2];
            const int o2_1 = 3 * pairs[2 * j + 3];
            const int o1_2 = 3 * pairs[2 * j + 4];
            const int o2_2 = 3 * pairs[2 * j + 5];
            const int o1_3 = 3 * pairs[2 * j + 6];
            const int o2_3 = 3 * pairs[2 * j + 7];

            fvec4 dx(xyz2[o2_0]     - xyz1[o1_0],
                     xyz2[o2_1]     - xyz1[o1_1],
                     xyz2[o2_2]     - xyz1[o1_2],
                     xyz2[o2_3]     - xyz1[o1_3]);
            fvec4 dy(xyz2[o2_0 + 1] - xyz1[o1_0 + 1],
                     xyz2[o2_1 + 1] - xyz1[o1_1 + 1],
                     xyz2[o2_2 + 1] - xyz1[o1_2 + 1],
                     xyz2[o2_3 + 1] - xyz1[o1_3 + 1]);
            fvec4 dz(xyz2[o2_0 + 2] - xyz1[o1_0 + 2],
                     xyz2[o2_1 + 2] - xyz1[o1_1 + 2],
                     xyz2[o2_2 + 2] - xyz1[o1_2 + 2],
                     xyz2[o2_3 + 2] - xyz1[o1_3 + 2]);

#ifdef COMPILE_WITH_PERIODIC_BOUNDARY_CONDITIONS
            dx -= round(dx * ibx) * bx;
            dy -= round(dy * iby) * by;
            dz -= round(dz * ibz) * bz;
#endif
            fvec4 r2 = dx * dx + dy * dy + dz * dz;
            rdf_bin_dist4_f32(r2, v_rmin, v_invbw, v_zero, v_maxb, r_min_f, r_max_f, edge_f, n_bins, h0, h1, h2, h3);
        }
        for (; j < n_pairs; j++) {
            const int o1 = 3 * pairs[2 * j + 0];
            const int o2 = 3 * pairs[2 * j + 1];
            fvec4 pos1(xyz1[o1], xyz1[o1 + 1], xyz1[o1 + 2], 0);
            fvec4 pos2(xyz2[o2], xyz2[o2 + 1], xyz2[o2 + 2], 0);
            fvec4 r12 = pos2 - pos1;
#ifdef COMPILE_WITH_PERIODIC_BOUNDARY_CONDITIONS
            fvec4 box_size(bx_s, by_s, bz_s, 0);
            fvec4 inv_box_size(ibx_s, iby_s, ibz_s, 0);
            r12 -= round(r12 * inv_box_size) * box_size;
#endif
            rdf_bin_dist_f32(sqrtf(dot3(r12, r12)), r_min_f, r_max_f, inv_bw_f, edge_f, n_bins, h0);
        }
        if (privatize) {
            for (int b = 0; b < n_bins; b++) {
                row_hist[b] += h0[b] + h1[b] + h2[b] + h3[b];
            }
        } else {
            for (int b = 0; b < n_bins; b++) {
                row_hist[b] += h0[b];
            }
        }
    }
}
