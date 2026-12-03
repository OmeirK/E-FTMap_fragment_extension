import os
import json
import time
import shutil
import argparse
import subprocess
import multiprocessing as mp

parser = argparse.ArgumentParser()

parser.add_argument('--job_file', '-f', help='The job file to be used for 3D placement')
parser.add_argument('--recdir', '-rd', help='Path to a directory with .pdb files of pre-aligned receptors to be used for docking')
parser.add_argument('--ligdir', '-ld', help='Path to a directory with mol files for template ligands, which will be used for docking')
parser.add_argument('--outdir', '-od', help='Name of an directory where the output will be stored')
parser.add_argument('--n_cpus', '-cpu', help='Number of cpus to use (default=28)', default=28, type=int)
parser.add_argument('--cpus_per_job', '-cpj', help='Number of CPUs to dedicate to each job', default=2, type=int)

args = parser.parse_args()

CMD_PATH='/projectnb/docking/omeir/E-FTMAP_molecular_stitching/E-FTMap_fragment_extension/02_3d_filtering'

def mp_func(cmd, ligid, logout):
    t1 = time.perf_counter()
    cmd = cmd.split('\t')
    result = subprocess.run(cmd, capture_output=True, text=True)
    t2 = time.perf_counter()
    #print(f'\t{ligid} Runtime: {t2 - t1}')
    outstr = f'{ligid}\t{t2 - t1}\n'
    #print(result)

    with open(logout, 'a') as fo:
        fo.write(outstr)

def init_worker():
    # Stop numpy/BLAS/OpenMP from spawning extra threads inside each worker
    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[v] = str(args.cpus_per_job)

def main():

    # Create the output directory
    os.makedirs(args.outdir, exist_ok=True)

    
    # Read the job file
    command_list = []
    logout = 'runtime_log_v6_3d.tsv'
    
    print(f'Assembling job file...')
    with open(args.job_file) as f:
        for line in f:
            l_data = line.strip().split('\t')
            lig_smi = l_data[0]
            lig_name = l_data[1]
            smarts = l_data[2]
            
            #t1 = time.perf_counter()
            cmd = f'python3\t{CMD_PATH}/ligand_3d_placement_v6.py\t-rd\t{args.recdir}\t-td\t{args.ligdir}\t-as\t{smarts}\t-ls\t{lig_smi}\t-ln\t{lig_name}\t-od\t{args.outdir}\t-nrc\t-nt\t{args.n_cpus}'
            command_list.append((cmd, lig_name, logout))


    
    t_init = time.perf_counter()
    n_workers = max(1, args.n_cpus // args.cpus_per_job)
    print(f'Starting {n_workers} with {args.cpus_per_job} CPUs/Job split over {args.n_cpus} total CPUs...')
    print(f'Generating conformers for {len(command_list)} compounds...')
    with mp.Pool(n_workers, initializer=init_worker) as pool:
        pool.starmap(mp_func, command_list, chunksize=1)

    t_end = time.perf_counter()

    print(f'Wall Clock Time: {t_end - t_init}')

if __name__=='__main__':
    main()

