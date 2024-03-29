#!/bin/bash
#SBATCH --job-name interneuron
#SBATCH --time=10:00:0
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 1
#SBATCH --output=out.txt
#SBATCH --error=err.txt
#SBATCH --partition=blaustein,hamstein

source /users/hanjia/miniconda3/etc/profile.d/conda.sh
conda activate snake1

cp -npr ../model/ ../analysis/ ../biology/ ../conn/ ../STP/ ../*.py ../*.csv .
cp -npt ../snakemake/scans.py .
mkdir -p out scans result

MODULE="rbg"

# RBG_EXC=(5000)
# RBG_PV=(7000)
# RBG_SOM=(2000)
# RBG_VIP=(3000)
RBG_EXC=(4500 5000 5500)
RBG_PV=(6500 7000 7500)
RBG_SOM=(1500 2000 2500)
RBG_VIP=(2500 3000 3500)

WEIGHT_RECORD="False"

result_list=()
out_list=()

# Run simulations
for a in "${RBG_EXC[@]}"; do
  for b in "${RBG_PV[@]}"; do
    for c in "${RBG_SOM[@]}"; do
      for d in "${RBG_VIP[@]}"; do
        result_list+=("scans/${a},${b},${c},${d}/results_pop.csv")
        out_list+=("scans/${a},${b},${c},${d}.out")
        if [ ! -f "scans/${a},${b},${c},${d}/results_pop.csv" ]; then
          #python simulate.py "scans/${a},${b},${c},${d}/touched" $MODULE $a $b $c $d $WEIGHT_RECORD
          sbatch simulate.sh "scans/${a},${b},${c},${d}/touched" $MODULE $a $b $c $d $WEIGHT_RECORD
        fi
      done
    done
  done
done

# Function to check if all files exist
check_files_exist() {
    for file in "${result_list[@]}"; do
        if [ ! -f "$file" ]; then
            return 1 # At least one file is missing
        fi
    done
    return 0 # All files exist
}

# Wait for files to be generated
echo "Waiting for simulations..."
while ! check_files_exist; do
    sleep 1
done
echo "All simulations done!"

mkdir -p result
python scans.py rbg_e rbg_pv rbg_som rbg_vip ${out_list[@]}
