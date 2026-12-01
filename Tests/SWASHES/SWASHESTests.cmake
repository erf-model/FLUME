# ---------------------------------------------------------------------------
# Steady states of SWASHES (Delestre et al. 2013) on sloping beds: bumps
# without friction, MacDonald channels with Manning friction, and a MacDonald
# channel under rain (Tests/SWASHES/README.md). Included from
# Tests/CMakeLists.txt, which defines flume_add_regtest.
#
# Tests/SWASHES/check_swashes.py compares the last plotfile with the exact
# solution of Tests/SWASHES/swashes.py. Each case runs at first and second
# order on 200 x 2 cells, on 3 ranks and 4 boxes of uneven size (64, 64, 64
# and 8 cells along the channel), from rest at the downstream level (bumps,
# short channels) or dry (long channels) to a time at which it is steady.
#
# The bounds are the errors measured on 200 cells (Verification.rst, SWASHES
# steady states) times 1.1, rounded up to two figures; --h-l1-min is the
# measured L1 error divided by 1.25, so that a change that makes the error
# much smaller is seen too. --steady bounds the change of the depth over the
# last steps (up to 2000) before the end. Measured in double precision; in
# single precision no change bound is below 1e-5.
# ---------------------------------------------------------------------------
set(sws_dir ${CMAKE_CURRENT_SOURCE_DIR}/SWASHES)
set(check_sws ${Python3_EXECUTABLE} ${sws_dir}/check_swashes.py sw)

# <case>:<order>:<L1 bound>:<L1 lower bound>:<largest depth error>:<largest
# discharge error>:<largest relative change of the depth over the last steps>.
# Every case but the two with a jump settles to 1e-10 or better (the bumps
# without friction to 1e-6 by 200 s); the jump of bump_shock moves back and
# forth within a cell, and that of short_shock at second order by up to
# 7e-6 of the depth. The change bound is about three times the change
# measured, and at least 1e-10.
set(sws_cases
    bump_subcritical:1:8.2e-4:5.9e-4:6.8e-3:6.6e-3:3e-6
    bump_subcritical:2:7.0e-5:5.0e-5:1.7e-3:1.6e-3:3e-6
    bump_transcritical:1:4.3e-3:3.0e-3:2.0e-2:1.3e-2:1e-10
    bump_transcritical:2:6.8e-4:4.9e-4:1.7e-2:2.9e-3:1e-10
    bump_shock:1:5.3e-3:3.8e-3:4.0e-2:3.3e-2:1.4e-3
    bump_shock:2:1.8e-3:1.2e-3:3.3e-2:7.6e-3:1.1e-3
    long_subcritical:1:4.9e-3:3.4e-3:2.8e-2:9.0e-3:1e-10
    long_subcritical:2:4.4e-5:3.1e-5:1.1e-3:2.1e-2:3e-10
    long_transcritical:1:6.5e-3:4.6e-3:1.3e-2:3.5e-3:1e-10
    long_transcritical:2:1.7e-5:1.1e-5:2.4e-4:3.0e-4:1e-10
    short_shock:1:3.6e-3:2.5e-3:1.2e-2:1.8e-2:2e-10
    short_shock:2:1.1e-3:7.4e-4:5.4e-4:3.9e-4:2e-5
    short_transcritical:1:2.6e-3:1.8e-3:3.7e-3:1.7e-3:1e-10
    short_transcritical:2:1.5e-5:1.0e-5:1.2e-3:1.5e-3:1e-10
    rain_subcritical:1:3.8e-3:2.7e-3:3.3e-2:8.6e-3:1e-10
    rain_subcritical:2:3.5e-5:2.4e-5:1.9e-3:2.0e-2:1e-10)

# The keys of each case. Bumps (paper section 3.1): 25 x 2 m, to 200 s, a
# stage at the downstream depth of the paper (2, 0.66 and 0.33 m; the bed is
# 0 there), which the transcritical flow leaves supercritical and does not
# feel. MacDonald channels (sections 3.2 and 3.3): L x 2L/25, a stage at h(L)
# where the flow leaves subcritical, an outflow side where it leaves
# supercritical; the long channels to 6000 s from dry, the short ones to
# 1000 s from rest at h(L). The rain is 0.001 m/s (3600 mm/h).
set(sws_bump_subcritical    200  flume.bc.out.level=2 flume.init.surface_elevation=2)
set(sws_bump_transcritical  200  flume.bc.out.level=0.66 flume.init.surface_elevation=0.66)
set(sws_bump_shock          200  flume.bc.out.level=0.33 flume.init.surface_elevation=0.33)
set(sws_long_subcritical    6000 flume.prob_hi=1000\ 80 flume.friction.manning=0.033
                                 flume.bc.out.type=stage flume.bc.out.level=0.7483235583183894)
set(sws_long_transcritical  6000 flume.prob_hi=1000\ 80 flume.friction.manning=0.0218
                                 flume.bc.out.type=outflow)
set(sws_short_shock         1000 flume.prob_hi=100\ 8 flume.friction.manning=0.0328
                                 flume.bc.out.type=stage flume.bc.out.level=2.878707967283852
                                 flume.init.surface_elevation=2.878707967283852)
set(sws_short_transcritical 1000 flume.prob_hi=100\ 8 flume.friction.manning=0.0328
                                 flume.bc.out.type=outflow
                                 flume.init.surface_elevation=0.6179439461794732)
set(sws_rain_subcritical    6000 flume.prob_hi=1000\ 80 flume.friction.manning=0.033
                                 flume.bc.out.type=stage flume.bc.out.level=0.7483235583183894
                                 flume.rain.type=constant flume.rain.rate=3600)

foreach(entry ${sws_cases})
    string(REPLACE ":" ";" f ${entry})
    list(GET f 0 case)
    list(GET f 1 o)
    list(GET f 2 l1)
    list(GET f 3 l1min)
    list(GET f 4 hmax)
    list(GET f 5 qmax)
    list(GET f 6 steady)
    if(FLUME_PRECISION STREQUAL "SINGLE" AND steady LESS 1e-5)
        set(steady 1e-5)
    endif()
    # In single precision short_transcritical at second order has a depth L1
    # error of 1.56e-5 against 1.29e-5 in double; every other case is within
    # its bound.
    if(FLUME_PRECISION STREQUAL "SINGLE" AND entry STREQUAL "short_transcritical:2:1.5e-5:1.0e-5:1.2e-3:1.5e-3:1e-10")
        set(l1 1.8e-5)
    endif()
    set(keys ${sws_${case}})
    list(POP_FRONT keys stop)
    if(case MATCHES "^bump_")
        set(deck ${sws_dir}/inputs_bump)
    else()
        set(deck ${sws_dir}/inputs_macdonald)
    endif()
    set(shock "")
    if(case MATCHES "_shock$")
        set(shock --shock-cells 3)
    endif()
    flume_add_regtest(swashes_${case}_order${o} NPROCS 3
        INPUTS ${deck}
        ARGS flume.order=${o} flume.bed.file=${sws_dir}/bed_${case}.asc
             flume.bc.in.file=${sws_dir}/hydrograph_${case}.txt
             flume.stop_time=${stop} flume.plot_int=2000 ${keys}
        CHECK ${check_sws} --case ${case} --time ${stop} --h-l1 ${l1} --h-l1-min ${l1min}
              --h-max ${hmax} --q-max ${qmax} ${shock} --steady ${steady})
endforeach()

# The scheme before flume.wet_bed_slope, flume.sources_in_stages and
# flume.bc.extrapolate_bed, pinned to the errors it gave on 200 cells: all
# three at 0 in long_subcritical (friction split from the stages, ghost
# cells on the bed of the boundary cell; depth L1 4.63e-3 at second order,
# a wiggle of 1.2e-3 that does not decay), and flume.wet_bed_slope = 0 in
# bump_transcritical (the bed has no slope at the ends and no friction acts,
# so the other two change nothing; L1 4.29e-4 against 6.15e-4 with the wet
# bed slope, whose sonic point costs more). With the default scheme both
# fail their bounds.
flume_add_regtest(swashes_long_subcritical_order2_old NPROCS 3
    INPUTS ${sws_dir}/inputs_macdonald
    ARGS flume.order=2 flume.bed.file=${sws_dir}/bed_long_subcritical.asc
         flume.bc.in.file=${sws_dir}/hydrograph_long_subcritical.txt
         flume.stop_time=6000 flume.plot_int=2000 flume.prob_hi=1000\ 80
         flume.friction.manning=0.033 flume.bc.out.type=stage
         flume.bc.out.level=0.7483235583183894
         flume.wet_bed_slope=0 flume.sources_in_stages=0 flume.bc.extrapolate_bed=0
    CHECK ${check_sws} --case long_subcritical --time 6000 --h-l1 5.1e-3 --h-l1-min 3.7e-3
          --h-max 1.3e-1 --q-max 4.0e-2 --steady 3e-3)
flume_add_regtest(swashes_bump_transcritical_order2_old NPROCS 3
    INPUTS ${sws_dir}/inputs_bump
    ARGS flume.order=2 flume.bed.file=${sws_dir}/bed_bump_transcritical.asc
         flume.bc.in.file=${sws_dir}/hydrograph_bump_transcritical.txt
         flume.stop_time=200 flume.plot_int=2000 flume.bc.out.level=0.66
         flume.init.surface_elevation=0.66 flume.wet_bed_slope=0
    CHECK ${check_sws} --case bump_transcritical --time 200 --h-l1 4.8e-4 --h-l1-min 3.4e-4
          --h-max 1.7e-2 --q-max 2.9e-3 --steady 1e-10)
