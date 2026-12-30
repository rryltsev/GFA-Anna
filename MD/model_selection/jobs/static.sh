set -e
for m in dpa mat-flash mat-flash-omat mat-pro mat-pro-omat; do
    (source jobs/env.sh "$m"; python src/static.py "$m" nomad/cu46zr46al8 binary ternary) >"runs/$m-static.log" 2>&1
done
