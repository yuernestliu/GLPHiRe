import os
import random
import subprocess
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans

# 保存序列为FASTA文件
def save_to_fasta(peps, output_file):
    with open(output_file, 'w') as f:
        for i, seq in enumerate(peps):
            f.write(f'>seq{i}\n')
            f.write(seq + '\n')

# 运行Clustal Omega生成多序列比对文件和距离矩阵
def run_clustalo(input_file, msa_output_file, output_dist_matrix):
    # 运行Clustal Omega生成多序列比对文件
    msa_command = f'clustalo -i {input_file} -o {msa_output_file} --force'
    subprocess.run(msa_command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    
    # 生成基于比对的距离矩阵
    distmat_command = f'clustalo -i {input_file} --distmat-out={output_dist_matrix} --full --force'
    subprocess.run(distmat_command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

# 读取Clustal Omega生成的距离矩阵文件
def load_distance_matrix(file):
    with open(file, 'r') as f:
        lines = f.readlines()

    # 跳过第一行的序列数量
    matrix = []
    for line in lines[1:]:
        # 每行从第二列开始读取距离值，忽略序列标签
        matrix.append(list(map(float, line.strip().split()[1:])))
    
    return np.array(matrix)

# 计算距离矩阵并进行聚类
def cluster_peptides(peps, i, output_filename, n_clusters=10):
    # 创建存储结果的文件夹
    base_folder = os.path.join('Data_output', f'{output_filename}_appendix')
    cluster_folder = os.path.join(base_folder, 'cluster_result')
    os.makedirs(cluster_folder, exist_ok=True)

    # 定义文件路径
    fasta_file = os.path.join(cluster_folder, f'peptides_{i}.fasta')
    msa_output_file = os.path.join(cluster_folder, f'aligned_peptides_{i}.fasta')
    dist_matrix_file = os.path.join(cluster_folder, f'distance_matrix_{i}.txt')
    
    # 保存序列为FASTA文件
    save_to_fasta(peps, fasta_file)
    
    # 使用Clustal Omega生成多序列比对文件和距离矩阵
    run_clustalo(fasta_file, msa_output_file, dist_matrix_file)
    
    # 读取距离矩阵
    distance_matrix = load_distance_matrix(dist_matrix_file)

    # 使用KMeans进行聚类, random_state=42表示固定随机种子
    kmeans = KMeans(n_clusters=n_clusters)
    clusters = kmeans.fit_predict(distance_matrix)

    # 创建DataFrame保存聚类结果
    df = pd.DataFrame({
        'Sequence': peps,
        'Cluster': clusters
    })

    # 按照Cluster排序
    df = df.sort_values(by='Cluster').reset_index(drop=True)

    # 保存聚类结果到CSV文件
    result_csv_file = os.path.join(base_folder, f'peptides_clusters_{i}.csv')
    df.to_csv(result_csv_file, index=False)

    return df

# 20种氨基酸的集合
AMINO_ACIDS = ['A', 'R', 'N', 'D', 'C', 'E', 'Q', 'G', 'H', 'I', 'L', 'K', 'M', 'F', 'P', 'S', 'T', 'W', 'Y', 'V']

# 从每类中随机抽取10个序列
def select_random_sequences(df, n_per_cluster=10):
    selected_peps = []
    # 获取唯一的类别
    unique_clusters = df['Cluster'].unique()
    
    # 从每个类别中随机抽取n个序列
    for cluster in unique_clusters:
        cluster_peps = df[df['Cluster'] == cluster]['Sequence']
        selected_peps.extend(cluster_peps.sample(n_per_cluster).tolist())
    
    return selected_peps

# 从每类中随机抽取1个序列并对其进行突变
def mutate_random_sequence(df):
    mutated_peps = []
    # 获取唯一的类别
    unique_clusters = df['Cluster'].unique()
    
    # 从每个类别中随机抽取1个序列
    for cluster in unique_clusters:
        sequence = df[df['Cluster'] == cluster]['Sequence'].sample(1).values[0]
        mutated_sequence = list(sequence)
        
        # 按照序列长度的倒数作为突变概率
        sequence_length = len(mutated_sequence)
        mutation_probability = 1 / sequence_length
        
        mutated = False
        for i in range(sequence_length):
            # 根据动态的突变概率决定是否突变
            if random.random() < mutation_probability:
                mutated_sequence[i] = random.choice(AMINO_ACIDS)
                mutated = True
        
        # 确保至少突变一次
        if not mutated:
            i = random.randint(0, sequence_length - 1)
            mutated_sequence[i] = random.choice(AMINO_ACIDS)
        
        # 将突变后的序列加入结果
        mutated_peps.append(''.join(mutated_sequence))
    
    return mutated_peps

def generate_new_peps(df, n_per_cluster=10):
    # 从每类中随机抽取10个序列
    selected_peps = select_random_sequences(df, n_per_cluster=n_per_cluster)
    
    # 从每类中随机抽取1个序列并突变
    mutated_peps = mutate_random_sequence(df)
    
    # 合并抽取的100个序列和突变的10个序列
    new_peps = selected_peps + mutated_peps
    
    # 创建标记列表，前100个为False（未突变），后10个为True（突变）
    mutation_flags = [False] * len(selected_peps) + [True] * len(mutated_peps)
    
    return new_peps, mutation_flags
