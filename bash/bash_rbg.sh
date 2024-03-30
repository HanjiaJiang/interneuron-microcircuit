#!/bin/bash
#SBATCH --job-name bash_rbg
#SBATCH --time=24:00:0
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 1
#SBATCH --output=out.txt
#SBATCH --error=err.txt
#SBATCH --exclude=hambach[41-44]

rsync -au ../model ../analysis ../biology ../conn ../STP ../makefig ../*.py ../*.csv .
mkdir -p out scans result tmp

# Module
MODULE="rbg"
TIME_LIMIT_PER_ROUND=3600
CHECK_INTERVAL=10

# Parameters
RBG_EXC=(4900 5000 5100)
RBG_PV=(6900 7000 7100)
RBG_SOM=(2200 2300 2400 2500 2600 2700 2800)
RBG_VIP=(3200 3300 3400 3500 3600 3700 3800)

# Caches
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

check_files_exist_echo() {
    declare -a arr=($@)
    for file in ${arr[@]}; do
        if [ ! -f "$file" ]; then
            echo "$file is missing!"
        fi
    done
}

# Run simulations
for a in "${RBG_EXC[@]}"; do
  for b in "${RBG_PV[@]}"; do
    tmp_list=()
    for c in "${RBG_SOM[@]}"; do
      for d in "${RBG_VIP[@]}"; do
        mkdir -p "scans/${a},${b},${c},${d}"
        tmp_list+=("scans/${a},${b},${c},${d}/results_pop.csv")
        result_list+=("scans/${a},${b},${c},${d}/results_pop.csv")
        out_list+=("scans/${a},${b},${c},${d}.out")
        if [ ! -f "scans/${a},${b},${c},${d}/results_pop.csv" ]; then
          echo "${a},${b},${c},${d} touched!"
          sbatch single.sh "scans/${a},${b},${c},${d}/touched" $MODULE $a $b $c $d
        fi
      done
    done
    # check if all result files exist for "RBG_PV=${a}, RBG_SOM=${b}".
    start=$SECONDS
    while [ $check_ok -eq 1 ]; do
      check_files_exist ${tmp_list[@]}
      check_ok=$?
      sleep CHECK_INTERVAL
      duration=$(( SECONDS - start ))
      if [ $duration -gt $TIME_LIMIT_PER_ROUND ]; then
        echo "${TIME_LIMIT_PER_ROUND} seconds reached!"
        break
      fi
    done
    # report missing files
    check_files_exist_echo ${tmp_list[@]}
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
