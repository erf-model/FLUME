# ---------------------------------------------------------------------------
# Open sides that let no water in (flume.bc.<name>.type = outflow) and the
# plain copy that does (zero_gradient); Tests/Outflow/README.md. Included
# from Tests/CMakeLists.txt, which defines flume_add_regtest.
#
# Tests/Outflow/check_outflow.py reads the out_<name> columns of the water
# balance: with --no-inflow none may fall or go below zero and the domain may
# not store more than it held and was given; with --takes-in the comparison
# run must have taken water in.
# ---------------------------------------------------------------------------
set(out_dir ${CMAKE_CURRENT_SOURCE_DIR}/Outflow)
set(check_out ${Python3_EXECUTABLE} ${out_dir}/check_outflow.py)

# --- A bed that steps down to the side ---------------------------------------
# Still water, 0.6 m deep in the boundary cells of side xlo and 0.5 m inside,
# moving at 1e-4 m/s into the domain (Tests/Outflow/inputs_step). With the
# plain copy the boundary face passes the discharge of the whole depth and
# the face inside only that above the step, so the boundary cell fills, its
# ghost cells rise with it and the inflow grows: by 300 s the 200.8 m3 have
# become 8974 m3 (zero_gradient; at least 10 times is required). An outflow
# segment acts as a wall while the discharge of the boundary cell points
# inward: no water enters, at either order. The flow then turns and the
# pond drains through the side: 147 m3 (148 m3 at second order) have left
# by 300 s, and at least 100 m3 is required, which a wall would not pass.
foreach(o 1 2)
    flume_add_regtest(outflow_step_no_inflow_order${o} NPROCS 1
        INPUTS ${out_dir}/inputs_step
        ARGS flume.order=${o} flume.bed.file=${out_dir}/bed_step.asc flume.bc.w.type=outflow
        OUTPUT "boundary segment w: outflow on xlo, cells 0 to 1 in y"
        CHECK ${check_out} --no-inflow --min-out 100)
endforeach()
flume_add_regtest(outflow_step_zero_gradient_takes_in NPROCS 1
    INPUTS ${out_dir}/inputs_step
    ARGS flume.bed.file=${out_dir}/bed_step.asc flume.bc.w.type=zero_gradient
    OUTPUT "boundary segment w: zero_gradient on xlo, cells 0 to 1 in y"
    CHECK ${check_out} --takes-in 10)

# --- Uniform flow down a slope toward an outflow side ------------------------
# Tests/Outflow/inputs_backwater: 1 m2/s down a slope of 0.02 with
# n = 0.1, normal depth 0.8122524 m, Froude number 0.44, from that state to
# 1500 s. Over the continued bed (flume.bc.extrapolate_bed = 1) the outflow
# ghost cells keep the surface slope, so the flow stays uniform up to the
# side: at second order every cell holds the normal depth and discharge to
# 1.2e-12 (bound 16384 epsilons); at first order the depth is 0.6 % low in
# every cell, the first-order offset of the bed-slope term
# (Docs/sphinx_doc/theory/SourceTerms.rst, Manning friction), and the
# discharge 1.6 % off at the inflow end (bound 2 %). Over the copied bed of
# flume.bc.extrapolate_bed = 0 the last face passes the discharge of the
# cell without the bed-slope term, and the flow backs up: at first order
# the last cell is 1.2812 m deep and the backwater reaches 55 m up the
# channel (pinned within 1 %; at second order 1.88 m, 91 m, not yet
# steady). Two ranks, boxes of 64, 64, 64 and 8 cells. The outflow rate
# is the growth of column out_out over the last line of the log; in single
# precision that column (3000 m3) holds 2e-4 m3 of rounding, and the rate
# is off by 5.5e-5.
set(bw_rtol_out_uniform 1e-9)
set(bw_rtol_out_copy 1e-6)
if(FLUME_PRECISION STREQUAL "SINGLE")
    set(bw_rtol_out_uniform 3e-4)
    set(bw_rtol_out_copy 3e-4)
endif()
set(bw_keys flume.bc.in.file=${CMAKE_CURRENT_SOURCE_DIR}/RatingCurve/inflow_2.txt)
set(check_bw ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/RatingCurve/check_rating.py chan
    --segment out --mode uniform --unit-discharge 1)
flume_add_regtest(outflow_backwater_uniform_order2 NPROCS 2
    INPUTS ${out_dir}/inputs_backwater
    ARGS ${bw_keys}
    CHECK ${check_bw} --depth 0.8122523963562355 --tol-eps 16384)
flume_add_regtest(outflow_backwater_uniform_order1 NPROCS 2
    INPUTS ${out_dir}/inputs_backwater
    ARGS ${bw_keys} flume.order=1
    CHECK ${check_bw} --depth 0.8122523963562355 --rtol 0.02 --rtol-out ${bw_rtol_out_uniform})
flume_add_regtest(outflow_backwater_copy_bed_order1 NPROCS 2
    INPUTS ${out_dir}/inputs_backwater
    ARGS ${bw_keys} flume.order=1 flume.bc.extrapolate_bed=0
    CHECK ${check_bw} --depth 1.2812 --rtol 0.01 --rtol-out ${bw_rtol_out_copy} --range 0 1)

# --- A bed that falls into the domain from both open sides -------------------
# Rain of 50 mm/h for 1200 s on the valley of Tests/Outflow/inputs_valley,
# 200 m2: 50 / 3.6e6 m/s * 200 m2 * 1200 s = 10/3 m3. The film runs away
# from sides xlo and xhi, so an outflow segment keeps all of it: the stored
# volume is the rain to 1e-12, and nothing crosses either side. With the
# plain copy of the boundary cell and its bed (zero_gradient, which keeps
# the copied bed under any flume.bc.extrapolate_bed) each side lets in
# 2.0e-3 m3, so the domain stores 1.0012 times the rain (at least 1.001
# times is required, and 3.33735467 m3 within 1e-6). Over a continued bed
# it would let in 5.72 m3 per side, 4.43 times the rain. Two ranks, both
# orders.
foreach(o 1 2)
    flume_add_regtest(outflow_valley_keeps_rain_order${o} NPROCS 2
        INPUTS ${out_dir}/inputs_valley
        ARGS flume.order=${o} flume.bed.file=${out_dir}/bed_valley.asc
             flume.bc.west.type=outflow flume.bc.east.type=outflow
        CHECK ${check_out} --no-inflow --expect-stored 3.3333333333333335)
endforeach()
flume_add_regtest(outflow_valley_zero_gradient_takes_in NPROCS 2
    INPUTS ${out_dir}/inputs_valley
    ARGS flume.bed.file=${out_dir}/bed_valley.asc
         flume.bc.west.type=zero_gradient flume.bc.east.type=zero_gradient
    CHECK ${check_out} --takes-in 1.001 --expect-stored 3.33735467 --rtol 1e-6)

# --- A pond beside two open sides ---------------------------------------------
# Rain on the rough plane of Tests/Outflow/inputs_pond collects against the
# wall at x = 200 m and reaches sides ylo and yhi. With the plain copy the
# pond takes water in through one side from about 890 s on: at 1200 s it
# stores 8069 m3 from 333 m3 of rain on the 3 ranks of the test (the growth
# starts from round-off, so the number depends on the boxes; zero_gradient;
# at least 5 times the rain is required). The plain copy is that of the bed
# too, whatever flume.bc.extrapolate_bed. With outflow segments no water enters and the pond drains through
# both sides (42 m3 by 1200 s; at least 30 m3 is required). Three ranks and 8
# boxes, so boxes of different ranks meet both sides; both orders.
foreach(o 1 2)
    flume_add_regtest(outflow_pond_no_inflow_order${o} NPROCS 3
        INPUTS ${out_dir}/inputs_pond
        ARGS flume.order=${o} flume.bc.s.type=outflow flume.bc.n.type=outflow
        CHECK ${check_out} --no-inflow --min-out 30)
endforeach()
flume_add_regtest(outflow_pond_zero_gradient_takes_in NPROCS 3
    INPUTS ${out_dir}/inputs_pond
    ARGS flume.bc.s.type=zero_gradient flume.bc.n.type=zero_gradient
    CHECK ${check_out} --takes-in 5)
