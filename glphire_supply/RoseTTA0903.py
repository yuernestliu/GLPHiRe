import os
import shutil
import subprocess
import concurrent.futures
import pandas as pd
import MDAnalysis as mda
from MDAnalysis.analysis import align
import glob

# 准备文件的函数，根据是否突变生成合适的文件名
def prepare_files(peptide_id, receptor_file, output_folder):
    peptide_pdb = os.path.join(output_folder, 'pdb_rank', f'{peptide_id}_rank.pdb')
    receptor_pdb = os.path.basename(receptor_file)
    target_folder = os.path.join(output_folder, 'RoseTTA_data', f'{peptide_id}_{os.path.splitext(receptor_pdb)[0]}')
    os.makedirs(target_folder, exist_ok=True)

    original_peptide_pdb = os.path.join(target_folder, f'{peptide_id}_rank.pdb')
    target_peptide_pdb = os.path.join(target_folder, 'A.pdb')

    shutil.copy(peptide_pdb, original_peptide_pdb)
    shutil.copy(original_peptide_pdb, target_peptide_pdb)

    target_receptor_pdb = os.path.join(target_folder, receptor_pdb)
    shutil.copy(receptor_file, target_receptor_pdb)

# 对齐文件的函数
def align_files(target_folder):
    folder_name = os.path.basename(target_folder)

    receptor_name = '_'.join(folder_name.split('_')[-2:])
    receptor_pdb = os.path.join(target_folder, f'{receptor_name}.pdb')
    peptide_pdb = os.path.join(target_folder, 'A.pdb')

    align_peptide_with_receptor(peptide_pdb, receptor_pdb, target_folder)

# 运行Rosetta进行对接
def dock_files(target_folder):
    os.chdir(target_folder)
    run_rosetta_docking()

# 对齐多肽和受体的函数
def align_peptide_with_receptor(peptide_pdb, receptor_pdb, output_folder):
    u1 = mda.Universe(receptor_pdb)
    u2 = mda.Universe(peptide_pdb)

    # 对齐CA原子
    aligner = align.AlignTraj(u2, u1, select='name CA and segid A and resid 1:28', in_memory=True)
    aligner.run()

    # 保存对齐后的多肽
    aligned_peptide_pdb = os.path.join(output_folder, "protein2_aligned.pdb")
    with mda.Writer(aligned_peptide_pdb, u2.atoms.n_atoms) as W:
        W.write(u2.atoms)

    # 合并受体和对齐后的多肽
    receptor_R = u1.select_atoms('segid R')
    aligned_peptide = u2.atoms
    new_universe = mda.Merge(receptor_R, aligned_peptide)

    # 保存合并后的PDB文件
    combined_pdb = os.path.join(output_folder, "combined_protein.pdb")
    with mda.Writer(combined_pdb, new_universe.atoms.n_atoms) as W:
        W.write(new_universe.atoms)

# 运行Rosetta进行对接
def run_rosetta_docking():
    combined_pdb = "combined_protein.pdb"
    if not os.path.exists(combined_pdb):
        raise FileNotFoundError(f"{combined_pdb} does not exist")
    

    # 预处理命令：进行FlexPepDock的预处理
    prepack_command = f"/data/kangwenqq/rosetta.binary.linux.release-371/main/source/bin/FlexPepDocking.default.linuxgccrelease -database /data/kangwenqq/rosetta.binary.linux.release-371/main/database -s {combined_pdb} -native {combined_pdb} -flexpep_prepack -ex1 -ex2aro"
    subprocess.run(prepack_command, shell=True, check=True)

    combined_pdb_0001 = "combined_protein_0001.pdb"
    if not os.path.exists(combined_pdb_0001):
        raise FileNotFoundError(f"{combined_pdb_0001} does not exist after prepack")

    # 对接命令：运行FlexPepDock进行对接
    docking_command = f"/data/kangwenqq/rosetta.binary.linux.release-371/main/source/bin/FlexPepDocking.default.linuxgccrelease -database /data/kangwenqq/rosetta.binary.linux.release-371/main/database -s {combined_pdb_0001} -native {combined_pdb} -out:file:silent decoys.silent -out:file:silent_struct_type binary -pep_refine -ex1 -ex2aro -use_input_sc -nstruct 100"
    subprocess.run(docking_command, shell=True, check=True)

    silent_file = "decoys.silent"
    if not os.path.exists(silent_file):
        raise FileNotFoundError(f"{silent_file} does not exist after docking")

    # 提取命令：从生成的对接结果中提取PDB文件
    extract_command = "/data/kangwenqq/rosetta.binary.linux.release-371/main/source/bin/extract_pdbs.linuxgccrelease -in:file:silent decoys.silent -in:file:silent_struct_type binary"
    subprocess.run(extract_command, shell=True, check=True)

# 从生成的PDB文件中提取得分
def extract_scores_from_pdbs(output_folder):
    pdb_files = sorted(glob.glob(os.path.join(output_folder, "combined_protein_0001_*.pdb")))
    best_score = float('inf')  # 初始化最优分数为正无穷大
    for pdb_file in pdb_files:
        with open(pdb_file) as f:
            for line in f:
                if line.startswith("score"):  # 查找以"score"开头的行
                    score = float(line.split()[1])  # 提取分数值
                    if score < best_score:  # 比较并更新最优分数
                        best_score = score
    return best_score  # 返回最优分数

# 对接评分的主函数
def docking_score(helixpool, pdb_files, i, output_filename):
    output_folder = os.path.join('Data_output', f'{output_filename}_appendix')  # 设置输出文件夹路径
    pdb_files = [os.path.join('Data_input', pdb_file) for pdb_file in pdb_files]  # 更新受体PDB文件路径
    results = []

    # 先准备文件
    for receptor_file in pdb_files:
        for peptide_id, peptide_seq in helixpool.items():
            prepare_files(peptide_id, receptor_file, output_folder)

    # 获取所有需要对接的文件夹路径
    target_folders = [os.path.join(output_folder, 'RoseTTA_data', f'{peptide_id}_{os.path.splitext(os.path.basename(receptor_file))[0]}')
                      for receptor_file in pdb_files for peptide_id in helixpool.keys()]

    # 先对齐所有文件
    for target_folder in target_folders:
        align_files(target_folder)

    # 使用多进程池并行处理对接任务
    with concurrent.futures.ProcessPoolExecutor(max_workers=36) as executor:
        futures = [executor.submit(dock_files, target_folder) for target_folder in target_folders]

        # 等待所有任务完成并处理结果
        for future in concurrent.futures.as_completed(futures):
            try:
                future.result()  # 这里可以捕获和处理异常
            except Exception as e:
                print(f"Exception occurred: {e}")

    # 提取所有对接结果的得分
    for receptor_file in pdb_files:
        for peptide_id in helixpool.keys():
            target_folder = os.path.join(output_folder, 'RoseTTA_data', f'{peptide_id}_{os.path.splitext(os.path.basename(receptor_file))[0]}')
            score = extract_scores_from_pdbs(target_folder)
            results.append((peptide_id, os.path.splitext(os.path.basename(receptor_file))[0], score))

    # 将结果转换为DataFrame
    results_df = pd.DataFrame(results, columns=['ID', 'Receptor', 'Score'])

    # 创建最终结果DataFrame，列包含：ID, peptides, 各个受体的分数
    final_results = pd.DataFrame(columns=['ID', 'peptides'] + [os.path.basename(pdb).split('.')[0] for pdb in pdb_files])

    # 将每个多肽的分数汇总到一行中
    results_list = []
    for peptide_id, group in results_df.groupby('ID'):
        scores = group.set_index('Receptor')['Score'].to_dict()
        scores['ID'] = peptide_id
        scores['peptides'] = helixpool[peptide_id]
        results_list.append(scores)

    # 将结果列表转换为DataFrame，并返回
    final_results = pd.concat([final_results, pd.DataFrame(results_list)], ignore_index=True)

    final_results.to_csv(os.path.join(output_folder, f'docking_scores_{i}.csv'), index=False)

    return final_results

def process_docking_results(final_results, output_filename, i, N_putBack):
    output_folder = f'Data_output/{output_filename}_appendix'

    # 读取 docking_scores_origin.csv 文件
    docking_scores_origin_path = os.path.join(os.getcwd(), 'docking_scores_origin.csv')
    docking_scores_origin = pd.read_csv(docking_scores_origin_path)

    # 计算每列的最大数
    median_GCGR = docking_scores_origin['GCGR_7V35'].max()
    median_GIPR = docking_scores_origin['GIPR_7FIN'].max()
    median_GLP1R = docking_scores_origin['GLP1R_7VBH'].max()

    # 筛选符合条件的好多肽（final_results中每个分数列都小于docking_scores_origin中的最大数）
    filtered_results = final_results[
        (final_results['GCGR_7V35'] <= median_GCGR) &
        (final_results['GIPR_7FIN'] <= median_GIPR) &
        (final_results['GLP1R_7VBH'] <= median_GLP1R)
    ]

    # 获取 docking_scores_origin.csv 中的绝对值最大值
    max_GCGR = docking_scores_origin['GCGR_7V35'].abs().max()
    max_GIPR = docking_scores_origin['GIPR_7FIN'].abs().max()
    max_GLP1R = docking_scores_origin['GLP1R_7VBH'].abs().max()

    # 绝对最大值归一化公式：x' = |x| / |x_max|
    filtered_results['GCGR_7V35'] = (filtered_results['GCGR_7V35'].abs() / max_GCGR).round(2)
    filtered_results['GIPR_7FIN'] = (filtered_results['GIPR_7FIN'].abs() / max_GIPR).round(2)
    filtered_results['GLP1R_7VBH'] = (filtered_results['GLP1R_7VBH'].abs() / max_GLP1R).round(2)

    # 计算 average_score 列
    filtered_results['average_score'] = filtered_results[['GCGR_7V35', 'GIPR_7FIN', 'GLP1R_7VBH']].mean(axis=1).round(2)

    # 按照 average_score 进行降序排序
    filtered_results = filtered_results.sort_values(by='average_score', ascending=False)

    # 读取 helixpool_{i}.csv 文件，并添加 helix 列
    helixpool_path = os.path.join(output_folder, f'helixpool_{i}.csv')
    helixpool = pd.read_csv(helixpool_path)

    # 匹配 ID 和 peptides 列，添加 helix 列
    merged_results = pd.merge(filtered_results, helixpool[['ID', 'helix']], on='ID', how='left')

    # 保存最终结果到 docking_scores_{i}.csv
    output_path = os.path.join(output_folder, f'docking_normalize_{i}.csv')
    merged_results.to_csv(output_path, index=False)

    # 选择得分最优的前 N_putBack 个多肽
    if not merged_results.empty:
        top_results = merged_results.head(N_putBack)
        BackPool = {row['ID']: row['peptides'] for index, row in top_results.iterrows()}
    else:
        BackPool = {}

    return BackPool  # 返回最佳多肽ID及其对应序列的字典
