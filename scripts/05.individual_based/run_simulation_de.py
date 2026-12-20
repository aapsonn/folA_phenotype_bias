# Author: Andrei Papkou (aapsonn@gmail.com)
# Individual-based simulation of one population with simuPOP (envs/simupop.yaml).
# Run from out_data/06.individual_based_simul_de/ (reads fitness_dictionary_de.npy, genotype_dictionary_de.npy), e.g.
#   python ../../scripts/05.individual_based/run_simulation_de.py --starting_genotype TGTGAAGAG \
#          --pop_size 1000 --mut_rate 1e-4 --n_gen 20000 --frequ_recording 5 --output_dir simulations/n1000m1e-4
# Start genotypes: 1100_random_starts_nuc_seed123.csv + 400_random_starts_nuc_seed123.csv (1,500 populations per condition).

from simuOpt import setOptions 
setOptions(alleleType='short', optimized=True, quiet=True)

import simuPOP as sim
import numpy as np
import sys
import os
import uuid
import re
import argparse

# Parse arguments
parser = argparse.ArgumentParser(description='Run simulation with given parameters')
parser.add_argument('--starting_genotype', type=str, help='Starting genotype',default="AAAAAAAAA")
parser.add_argument('--pop_size', type=int, help='Population size',default=10000)
parser.add_argument('--n_gen', type=int, help='Number of generations',default=20000)
parser.add_argument('--mut_rate', type=float, help='Mutation rate',default=1e-6)
parser.add_argument('--frequ_recording', type=int, help='Frequency of recording',default=1)
## add argument output directory
parser.add_argument('--output_dir', type=str, help='Output directory')

args = parser.parse_args()




## Parameters
pop_size = args.pop_size
n_gen = args.n_gen
mut_rate = args.mut_rate
starting_genotype = args.starting_genotype
frequ_recording = args.frequ_recording
output_dir = args.output_dir
simulation_id = str(uuid.uuid4())[0:8]  # Generates a random UUID.

##############
## Functions
##############

def initGenotypeFromSeq(pop,seq):
    freqs= {
        "A":[1,0,0,0],
        "C":[0,1,0,0],
        "G":[0,0,1,0],
        "T":[0,0,0,1]
        }
    for loci,allele in enumerate(list(seq)):
        sim.initGenotype(pop, freq=freqs[allele], loci = loci)

def output_haplonum(pop):
    # Define the file path
    filename = output_dir +"/"+ simulation_id + "_haplonum.csv"

    # Get current generation and ploidy
    gen = pop.dvars().gen
    
    # Open the file for appending
    with open(filename, "a") as f:
        # Check if the file is empty and write the header
        if os.stat(filename).st_size == 0:
            f.write("simulation_id,gen,start,genotype_ind,count\n")

        for loci, genotype_num in pop.dvars().haploNum.items():
            for genotype, count in genotype_num.items():
                genotype_ind = genotype_dict[tuple(genotype)]
                f.write(f"{simulation_id}, {gen}, {starting_genotype}, {genotype_ind}, {count}\n")
                
    return True 

def output_mutations(output):
    # Define the file path
    filename = output_dir + "/"+ simulation_id + "_mutations.txt"

    # Open the file for appending
    with open(filename, "a") as f:
        # Check if the file is empty and write the header
        if os.stat(filename).st_size == 0:
            f.write("simulation_id,gen,chrom,loci,orig,mut,from_fitness,from_genotype\n")

        if output:
            for line in output.splitlines():
                line = re.sub(r"\t",",", line)
                f.write(f"{simulation_id},{line}\n")
                
    return True 

def assign_genotype_field(pop):
    
    for ind in pop.individuals():
        ind_gen = ind.genotype()
        geno = genotype_dict[tuple(ind_gen)] 
        ind.setInfo(value = geno, field  = 'geno')  
     
    return True

################################
######### Initialize population
################################

fitness_dict = np.load('fitness_dictionary_de.npy',allow_pickle='TRUE').item()
genotype_dict = np.load('genotype_dictionary_de.npy',allow_pickle='TRUE').item()

################################
######### Load data
################################

pop = sim.Population(size=pop_size, ploidy=1, loci=[9], 
                     infoFields=['fitness','geno'])


initGenotypeFromSeq(pop,starting_genotype)

# Assign fitness and genotype to info fields
for ind in pop.individuals():
    ind_gen = ind.genotype()
    geno = genotype_dict[tuple(ind_gen)] 
    fitn = fitness_dict[tuple(ind_gen)] 
    ind.setInfo(value = geno, field  = 'geno') 
    ind.setInfo(value = fitn, field  = 'fitness') 

# Run simulation

simulator=sim.Simulator(pop, rep=1)

simulator.evolve(
    preOps=[
        sim.AcgtMutator(rate=[mut_rate], model='JC69',output=output_mutations,infoFields=['fitness','geno']),
        sim.MapSelector(loci =[0,1,2,3,4,5,6,7,8], fitness = fitness_dict)
        ],
    matingScheme=sim.RandomSelection(ops=[
        sim.CloneGenoTransmitter(),
            ]),
    postOps=[
        sim.Stat(haploFreq=[(0,1,2,3,4,5,6,7,8)], step=frequ_recording ),
        sim.PyOperator(func=output_haplonum, step=frequ_recording ),
        sim.PyOperator(func=assign_genotype_field,step=frequ_recording ), # assing genotype field. because mutation are rare and info field is copied to ofspring no need to execute every generation 
    ],

    gen = n_gen
 )

