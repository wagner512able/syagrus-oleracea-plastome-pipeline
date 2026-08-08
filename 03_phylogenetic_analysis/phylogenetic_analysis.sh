#!/bin/bash
# Author: Wagner Nunes Ribeiro

# ALIGN PCG SEQUENCES
for f in *fasta; do mafft $f > $f.ali; done

# FILTER ALIGNMENT WITH TRIMAL
for f in *fasta.ali; do trimal -in $f -out $f.trim -automated1; done

# TO CONCATENATE TREES, WE HAVE USED CATFASTA2PHYML (AS AN ALTERNATIVE TO GBLOCKS)
catfasta2phyml.pl -c -f *fasta.ali.trim > concatenado.fasta

# PREPARE 'PARTITIONS' FILE TO INSERT IN THE NEXT COMMAND
# nexus
begin sets;
charset accD = 1-1467;
charset atpA = 1468-2991;
charset atpB = 2992-4482;
charset atpE = 4483-4887;
charset atpF = 4888-5442;
charset atpH = 5443-5688;
charset atpI = 5689-6432;
charset ccsA = 6433-7398;
charset infA = 7399-7632;
charset matK = 7633-9174;
charset ndhA = 9175-10254;
charset ndhC = 10255-10595;
charset ndhD = 10596-12098;
charset ndhE = 12099-12392;
charset ndhF = 12393-14629;
charset ndhG = 14630-15160;
charset ndhH = 15161-16342;
charset ndhI = 16343-16861;
charset ndhJ = 16862-17338;
charset ndhK = 17339-18075;
charset petA = 18076-19038;
charset petD = 19039-19560;
charset petG = 19561-19674;
charset petL = 19675-19770;
charset petN = 19771-19860;
charset psaA = 19861-22113;
charset psaB = 22114-24318;
charset psaC = 24319-24564;
charset psaI = 24565-24675;
charset psaJ = 24676-24840;
charset psbA = 24841-25901;
charset psbB = 25902-27428;
charset psbC = 27429-28814;
charset psbD = 28815-29876;
charset psbE = 29877-30128;
charset psbF = 30129-30248;
charset psbH = 30249-30470;
charset psbJ = 30471-30593;
charset psbK = 30594-30779;
charset psbL = 30780-30860;
charset psbM = 30861-31118;
charset psbT = 31119-31227;
charset rbcL = 31228-32682;
charset rpl14 = 32683-33051;
charset rpl16 = 33052-33459;
charset rpl20 = 33460-33813;
charset rpl22 = 33814-34190;
charset rpl32 = 34191-34348;
charset rpl33 = 34349-34459;
charset rpl36 = 34460-34573;
charset rpoA = 34574-35587;
charset rpoB = 35588-38794;
charset rpoC1 = 38795-40842;
charset rpoC2 = 40843-44955;
charset rps11 = 44956-45366;
charset rps14 = 45367-45669;
charset rps15 = 45670-45939;
charset rps16 = 45940-46191;
charset rps18 = 46192-46497;
charset rps2 = 46498-47202;
charset rps3 = 47203-47859;
charset rps4 = 47860-48465;
charset rps8 = 48466-48864;
end;

# RUN IQ-TREE3
tmux
iqtree3 -s concatenado.fasta -p particoes.txt -m MFP+MERGE -B 1000 -T 20
