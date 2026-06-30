from glphire_supply import genPep0316 as gp
from glphire_supply import Dssp0903 as ds
from glphire_supply import RoseTTA0903 as rt
from glphire_supply import cluster0903 as cl

import os
import sys
import ast
import time
import pandas as pd

# 读取参数文件的函数
def read_parameters(file_path):
    parameters = {}
    with open(file_path, 'r') as file:
        for line in file:
            # 忽略注释和空行
            if line.startswith('#') or not line.strip():
                continue
            # 分割行成键和值
            key, value = line.split('=', 1)
            key = key.strip()
            value = value.strip()
            # 尝试将值转换为Python对象
            try:
                parameters[key] = ast.literal_eval(value)
            except (ValueError, SyntaxError):
                # 如果转换失败，则保留为字符串
                parameters[key] = value
    return parameters

# 筛选数据的函数，只筛选当前迭代的文件，且筛选average_score > 0.9
def select_data(threshold, output_filename):
    result_df = pd.DataFrame()
    appendix_dir = f'Data_output/{output_filename}_appendix'

    if not os.path.exists(appendix_dir):
        print(f'Directory not found: {appendix_dir}')
        return result_df

    for filename in os.listdir(appendix_dir):
        if filename.startswith('docking_normalize_') and filename.endswith('.csv'):
            file_path = os.path.join(appendix_dir, filename)
            df = pd.read_csv(file_path)

            filtered_df = df[df['average_score'] >= threshold]
            result_df = pd.concat([result_df, filtered_df], ignore_index=True)

    result_df = result_df.sort_values(by='average_score', ascending=False)

    output_path = f'Data_output/{output_filename}.csv'
    result_df.to_csv(output_path, index=False)
    print(f'Saved filtered data to {output_path}')
    
    return result_df

# 主程序
if __name__ == "__main__":
    start_time = time.time()

    if len(sys.argv) != 2:
        print("Usage: python3 24.09.02_GLPHiRe.py <output_filename>.csv")
        sys.exit(1)

    output_filename = sys.argv[1].replace('.csv', '')

    # 如果附录目录不存在，则创建它
    if not os.path.exists(f'Data_output/{output_filename}_appendix'):
        os.makedirs(f'Data_output/{output_filename}_appendix')

    # 参数文件的路径
    file_path = './parameters.txt'

    # 读取参数
    params = read_parameters(file_path)

    # 使用参数
    csv_file = params['csv_file']
    pdb_files = params['pdb_files']
    N_newPiptide = params['N_newPiptide']
    N_for_docking = params['N_for_docking']
    N_putBack = params['N_putBack']
    max_peptide_count = params['max_peptide_count']
    max_iterations = params['max_iterations']
    threshold = params['threshold']

    # 从CSV文件读取肽段和分数
    peptides, scores = gp.readCSVtoPeptides(csv_file)
    # 最大允许的梯元设置为pipPool中最长的肽段长度的一半
    limitLadderonSize = int(max([len(i) for i in peptides])/2)

    i = 0
    while i < max_iterations:
        # 生成新的肽段池
        PipPoolBook = gp.getPipPoolBookWithScores(peptides, scores, limitLadderonSize=limitLadderonSize)
        peps = gp.genNewPips(PipPoolBook, peptides, N=N_newPiptide)
        # peps = ['HAEGTFTSDVSSYLEGQAAKEFIAWLVKGR', 'HSQGTFTSDYSKYLDSRRAQDFVQWLMNT', 'YAEGTFISDYSIAMDKIHQQDFVNWLLA', 
        # 'HSQGTFTSDYSKYLDEQAAKEFIAWLMNT', 'YAEGTFTSDYSIALDKIAQKAFVQWLIA','HAQGTFTSDKSKYLDERAAQDFVQWLLD',
        # 'YAQGTFTSDYSKYLDEKRAKEFVQWLLD','YAQGTFTSDYSILLDKKAQAAFIEYLLE','HAHGTFTSDLSKLKEEQRQAEFIEWLKA']
        
        # 对肽段进行聚类
        cluster_df = cl.cluster_peptides(peps, i, output_filename, n_clusters=10)
        new_peps, mutation_flags = cl.generate_new_peps(cluster_df, n_per_cluster=10)

        # 使用ColabFold和DSSP进行螺旋预测
        peptide_dict = ds.run_colabfold(new_peps, mutation_flags, i, output_filename)
        dssp_results = ds.predict_helicity_with_dssp(i, output_filename)
        helix_data_sorted = ds.analyze_dssp_results(i, output_filename, peptide_dict, dssp_results)

        # 创建螺旋池
        helixpool = ds.create_helixpool(i, helix_data_sorted, N_for_docking, output_filename)

        # 进行对接评分
        final_results = rt.docking_score(helixpool, pdb_files, i, output_filename)
        BackPool = rt.process_docking_results(final_results, output_filename, i, N_putBack)

        # 更新肽段和分数
        for pep in BackPool.values():
            peptides.append(pep)
            scores.append(90)

        # 筛选数据并检查生成的肽段数量是否已达到上限
        result_df = select_data(threshold, output_filename)
        if len(result_df) >= max_peptide_count:
            print(f'生成的肽段数量已达到上限，共生成{len(result_df)}个肽段。')
            break

        i += 1

    # 如果达到最大迭代次数但未达到生成肽段的上限数量
    if i == max_iterations and len(result_df) < max_peptide_count:
        print(f'已达到最大迭代次数{i}次，但未达到生成肽段的上限数量')

    end_time = time.time()
    elapsed_time = end_time - start_time
    # 打印运行时间花费了x时x分x秒
    print(f'运行时间：{elapsed_time//3600}时{elapsed_time%3600//60}分{elapsed_time%60}秒')
