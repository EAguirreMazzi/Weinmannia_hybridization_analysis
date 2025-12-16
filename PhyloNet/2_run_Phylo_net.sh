bgmod -L 40 /a.eduardo/eaguirre

for MR in {1..4}
do
  mkdir -p net${MR}
  touch net${MR}/net${MR}_seeds.txt
  for i in {1..10}
  do
    SEEDi=$RANDOM
    echo run${i} $SEEDi >> net${MR}/net${MR}_seeds.txt
    sed "s/\[max_reticulation\]/$MR/g" net.nex > net${MR}/tmp_net${MR}_run${i}.nex
    sed -i "s/\[seed\]/$SEEDi/g" net${MR}/tmp_net${MR}_run${i}.nex
    bsub -G compute-christine.e.edwards -q general -g /a.eduardo/eaguirre -R "rusage[mem=4GB]" \
         -a "docker(amazoncorretto:8)" /bin/bash -c \
         "java -jar /storage1/fs1/christine.e.edwards/Active/aguirre/PhyloNet/PhyloNet.jar net${MR}/tmp_net${MR}_run${i}.nex > net${MR}/net${MR}_run${i}.out"
  done
done

#java -jar /storage1/fs1/christine.e.edwards/Active/aguirre/PhyloNet/PhyloNet.jar net${MR}/tmp_net${MR}_run${i}.nex > net${MR}/net${MR}_run${i}.out


