#!/bin/bash
#SBATCH --job-name bash
#SBATCH --time=24:00:0
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 1
#SBATCH --output=out.txt
#SBATCH --error=err.txt
#SBATCH --exclude=hambach[41-44]

rsync -au ../model ../analysis ../biology ../conn ../STP ../makefig ../*.py ../*.csv .
mkdir -p out scans result tmp

MODULE="rbg_seed"

RBG_EXC=5000
RBG_PV=(7200)
RBG_SOM=(2600 2700 2800)
RBG_VIP=(3400 3500 3600)
SEED=(55 56)

result_list=()
out_list=()
check_ok=1

# Function to check if all files exist
check_files_exist() {
    declare -a arr=($@)
    for file in ${arr[@]}; do
        if [ ! -f "$file" ]; then
            return 1 # At least one file is missing
        fi
    done
    return 0 # All files exist
}

# Run simulations
for a in "${RBG_PV[@]}"; do
  for b in "${RBG_SOM[@]}"; do
    for c in "${RBG_VIP[@]}"; do
      for d in "${SEED[@]}"; do
        mkdir -p "scans/${a},${b},${c},${d}"
        result_list+=("scans/${a},${b},${c},${d}/results_pop.csv")
        out_list+=("scans/${a},${b},${c},${d}.out")
        if [ ! -f "scans/${a},${b},${c},${d}/results_pop.csv" ]; then
          echo "${a},${b},${c},${d} touched!"
          sbatch simulate.sh "scans/${a},${b},${c},${d}/touched" $MODULE $a $b $c $d $RBG_EXC
        fi
      done
    done
    # check if all result files exist for "RBG_PV=${a}, RBG_SOM=${b}".
    start=$SECONDS
    while [ $check_ok -eq 1 ]; do
      check_files_exist ${result_list[@]}
      check_ok=$?
      sleep 3
      duration=$(( SECONDS - start ))
      if [ $duration -gt 1800 ]; then
        echo "30 minutes reached!"
        break
      fi
    done
    check_ok=1
    echo "RBG_PV=${a}, RBG_SOM=${b} finished!"
  done
done

check_files_exist ${result_list[@]}
check_ok=$?
if [  $check_ok -eq 1 ]; then
  echo "Some simulations failed!"
else
  echo "Simulations all finished! Running results."
  source /users/hanjia/miniconda3/etc/profile.d/conda.sh
  conda activate snake1
  python scans.py rbg_pv rbg_som rbg_vip seed ${out_list[@]}
  echo "Results generated!"
fi
