set(bench_files
    radial_exch.R
    radial_exch_het.R
)

set(runtime_files
    radial_exch_rt.R
)

ADD_BENCH_TARGET(
    radial_exch_bench
    bench_files
    runtime_files
    "radial_exch"
)

add_dependencies(${BENCHTARGET} radial_exch_bench)
