# Recoil comparison, 2026-12-18

Use the SubMIT wmassdevrolling container, eight free logical CPUs on submit82, and the paths in run.sh.
The private repository snapshot at WRemnants/.recoil-verus-jax is 043ab408d400905ef2ad6945e585e6d3362d4b0a.
Build it with bash verus/build.sh in the container using Verus 0.2026.12.13.c2ee748
and Rust 1.100.1. The local RecoilCalibration checkout must be ab054a3 because run.sh
omits only the ROOT diagnostics by line number. No original files are edited.
Use a fresh results directory for new studies by updating D and the paths in the helper scripts.
The following commands are for the container, after binding /ceph/submit and /work/submit.

```bash
cd /ceph/submit/data/user/d/david_w/RecoilCalibration/261218_verus
B=/work/submit/david_w/WRemnants/scripts/studies/recoil_benchmark
run() { bash "$B/run.sh" "$@"; }
run jax z_perp z_para
run tf z_perp z_para
run jaxlinear z_perp z_para --strict-extrapolation
run jaxrepeat z_para --strict-extrapolation
run tfrepeat z_para
run tfrepeat2 z_para
run jaxrepeat2 z_para --strict-extrapolation
run jaxold export
run jaxwide export
run legacy export
run jaxstrict export
run check jaxold jaxstrict >strict.log
run check jaxwide >scan.log
bash "$B/wide.sh" >wide.log
run inference >inference.log
bash "$B/refits.sh" >refits.log
for i in 1 2; do
    for k in jaxstrict legacy; do
        cp "$k/export.time" "$k/export$i.time"
        run "$k" export
    done
done
python3 "$B/report.py" >comparison.html
```

The report includes fixed commentary and observations from this study. Refresh the text for other runs.
The initial two-component TF and default JAX runs and first legacy export had an NFS
stale handle on the shell wrapper after GNU time returned. The timed processes all
exited successfully and their files were read by the comparisons.
