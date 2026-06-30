import os
import random
import shutil
import subprocess
import concurrent.futures
import pandas as pd
from Bio.PDB import PDBParser, DSSP

def run_colabfold_for_file(fasta_filename, peptides, fasta_files, i, colabfold_results_folder, pdb_rank_folder, exe_name):
    j = fasta_files.index(fasta_filename)
    peptide = peptides[j]
    
    # 判断是否是突变的序列，根据文件名中的 _mutated 后缀来判断
    is_mutated = '_mutated' in fasta_filename

    # 构建colabfold_batch命令
    mutation_suffix = '_mutated' if is_mutated else ''
    output_folder = os.path.join(colabfold_results_folder, f'peptide{i}_{j}{mutation_suffix}_results')
    colabfold_command = [exe_name, '--amber', '--templates', '--num-recycle', '3', '--use-gpu-relax', '--model-type', 'auto', fasta_filename, output_folder]

    # 运行colabfold命令
    try:
        subprocess.run(colabfold_command, check=True)
        print(f'Structure prediction completed for peptide{i}_{j}{mutation_suffix}')
        peptide_dict = {f'peptide{i}_{j}{mutation_suffix}': peptide}

        # 移动 PDB 文件
        for file in os.listdir(output_folder):
            if file.startswith(f'peptide{i}_{j}{mutation_suffix}_relaxed_rank_001') and file.endswith('.pdb'):
                src_file = os.path.join(output_folder, file)
                new_file_name = f'peptide{i}_{j}{mutation_suffix}_rank.pdb'
                dst_file = os.path.join(pdb_rank_folder, new_file_name)
                shutil.copy(src_file, dst_file)
                print(f'Moved {file} to {pdb_rank_folder} as {new_file_name}')
    except subprocess.CalledProcessError as e:
        print(f'An error occurred during structure prediction for peptide{i}_{j}{mutation_suffix}: {e}')
        peptide_dict = {}

    return peptide_dict

# 修改后的 run_colabfold 函数
def run_colabfold(peptides, mutation_flags, i, output_filename, exe_name='colabfold_batch'):
    # 设置基础文件夹路径
    base_folder = os.path.join('Data_output', f'{output_filename}_appendix')
    fasta_folder = os.path.join(base_folder, 'create_fasta')
    colabfold_results_folder = os.path.join(base_folder, 'colabfold_results')
    pdb_rank_folder = os.path.join(base_folder, 'pdb_rank')

    # 确保这些文件夹存在
    for folder in [fasta_folder, colabfold_results_folder, pdb_rank_folder]:
        os.makedirs(folder, exist_ok=True)

    # 创建 FASTA 文件
    fasta_files = []
    for j, (peptide, is_mutated) in enumerate(zip(peptides, mutation_flags)):
        # 如果是突变的序列，文件名加上_mutated
        mutation_suffix = '_mutated' if is_mutated else ''
        fasta_filename = os.path.join(fasta_folder, f'peptide{i}_{j}{mutation_suffix}.fasta')
        with open(fasta_filename, 'w') as f:
            f.write(f'>peptide{i}_{j}{mutation_suffix}\n{peptide}')
        fasta_files.append(fasta_filename)

    # 使用并发执行
    peptide_dict = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=3) as executor:
        results = executor.map(run_colabfold_for_file, fasta_files, [peptides]*len(fasta_files),
                               [fasta_files]*len(fasta_files), [i]*len(fasta_files), 
                               [colabfold_results_folder]*len(fasta_files), [pdb_rank_folder]*len(fasta_files),
                               [exe_name]*len(fasta_files))
        for result in results:
            peptide_dict.update(result)

    return peptide_dict

# 修改后的 predict_helicity_with_dssp 函数
def predict_helicity_with_dssp(i, output_filename):
    # 设置PDB文件和输出CSV文件的路径
    base_folder = os.path.join('Data_output', f'{output_filename}_appendix')
    pdb_folder_path = os.path.join(base_folder, 'pdb_rank')  # PDB文件的新位置

    # 初始化PDB解析器
    pdb_parser = PDBParser()

    # 初始化结果列表
    dssp_results = []
    
    # 遍历指定文件夹中的每个文件
    for filename in os.listdir(pdb_folder_path):
        if filename.startswith(f"peptide{i}") and filename.endswith(".pdb"):  # 确保是PDB文件
            pdb_path = os.path.join(pdb_folder_path, filename)  # 完整的PDB文件路径
            structure_id = filename[:-4]  # 提取结构ID
            structure = pdb_parser.get_structure(structure_id, pdb_path)  # 解析PDB文件
            model = structure[0]  # 获取第一个模型

            # 尝试使用DSSP分析该模型
            try:
                dssp = DSSP(model, pdb_path)
                # 遍历DSSP分析结果
                for key in dssp.keys():
                    chain_id, residue_id = key[0], key[1][1]
                    amino_acid, sec_structure, accessibility = dssp[key][1], dssp[key][2], dssp[key][3]
                    dssp_results.append([structure_id, chain_id, residue_id, amino_acid, sec_structure, accessibility])
            except Exception as e:
                print(f"Error processing {filename}: {e}")
    
    # 返回DSSP分析结果
    return dssp_results

def analyze_dssp_results(i, output_filename, peptide_dict, dssp_results):
    # 设置基础目录路径
    base_folder = f'Data_output/{output_filename}_appendix'

    # 将DSSP结果列表转换为DataFrame
    dssp_data = pd.DataFrame(dssp_results, columns=['PDB ID', 'Chain ID', 'Residue ID', 'Amino Acid', 'Secondary Structure', 'Accessibility'])

    # 每个PDB ID中'H'的数量
    helix_counts = dssp_data[dssp_data['Secondary Structure'] == 'H'].groupby('PDB ID').size()

    # 每个PDB ID的总记录数
    total_counts = dssp_data.groupby('PDB ID').size()

    # 'H'的占比
    helix_proportions = (helix_counts / total_counts).rename('Helix Proportion')

    # 创建DataFrame
    helix_proportion_df = helix_proportions.reset_index()

    # 对每个PDB ID，获取对应的肽链序列
    helix_proportion_df['peptides'] = helix_proportion_df['PDB ID'].apply(
        lambda pdb_id: peptide_dict.get(pdb_id.split('_rank')[0], '')
    )

    # 添加ID列
    helix_proportion_df['ID'] = helix_proportion_df['PDB ID'].apply(lambda pdb_id: pdb_id.split('_rank')[0])

    # 选择需要的列并按照Helix Proportion从大到小排序
    helix_proportion_df = helix_proportion_df[['ID', 'peptides', 'Helix Proportion']].sort_values(by='Helix Proportion', ascending=False)

    helix_data_sorted = helix_proportion_df.rename(columns={'Helix Proportion': 'helix'})

    # 选择需要的列并导出到新的CSV文件
    helix_export_path = os.path.join(base_folder, f'dssp_helix_{i}.csv')
    helix_data_sorted.to_csv(helix_export_path, index=False, header=['ID', 'peptides', 'helix'])

    return helix_data_sorted

def create_helixpool(i, helix_data_sorted, N_for_docking, output_filename):
    # 设置基础目录路径
    base_folder = f'Data_output/{output_filename}_appendix'

    # 初始化选中的肽段DataFrame
    selected_helix_peptides = pd.DataFrame()

    # 遍历helix值，从大到小
    for helix_value in helix_data_sorted['helix'].unique():
        # 如果已选中足够数量的肽段，则终止循环
        if len(selected_helix_peptides) >= N_for_docking:
            break

        # 筛选出当前helix值的所有肽段
        helix_peptides = helix_data_sorted[helix_data_sorted['helix'] == helix_value]

        # 需要的肽段数
        needed = N_for_docking - len(selected_helix_peptides)

        # 如果当前helix值的肽段数超过所需数量，则随机选择
        if len(helix_peptides) > needed:
            selected_helix_peptides = pd.concat([selected_helix_peptides, helix_peptides.sample(n=needed)])
        else:
            # 否则，选择所有当前helix值的肽段
            selected_helix_peptides = pd.concat([selected_helix_peptides, helix_peptides])

    # 创建helixpool字典，包含{'ID': 'peptides'}
    helixpool = dict(zip(selected_helix_peptides['ID'], selected_helix_peptides['peptides']))

    # 保存到文件中
    helixpool_path = os.path.join(base_folder, f'helixpool_{i}.csv')
    selected_helix_peptides[['ID', 'peptides', 'helix']].to_csv(helixpool_path, index=False)
    
    return helixpool

