
root_folder="/home/jiang/git/interneuron-microcircuit-hj/STP"

# Copy necessary files for simulation
rsync -auv $root_folder/*.py $root_folder/*.sh .

python stp.py
python stpfit.py
