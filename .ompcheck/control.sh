set -eu
export TMPDIR="$PWD"
sed '/++out_of_range_checks;/c\        std::cout << "check_exist_pair massive out\\n";' ../structure.cpp >verbose.cpp
g++ -std=c++17 -O2 -march=native -I.. -fopenmp verbose.cpp globals.o pair.o main.o helix.o heliset.o energy_calculations.o folding.o generate_perehod.o perehod.o approxim.o -o verbose
sed 's/(1,2,4,8,16)/(16,)/' measure.py >one.py
python3 one.py verbose verbose verbose >control.txt
cd full
time -p OMP_NUM_THREADS=16 OMP_DYNAMIC=FALSE ../after >stdout.log
