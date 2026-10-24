set(bench_files
    template.R
)

set(runtime_files
    template_rt.R
)

ADD_BENCH_TARGET(
    template_bench
    bench_files
    runtime_files
    "template"
)

add_dependencies(${BENCHTARGET} template_bench)
