import os
import random
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd

# 保存序列为FASTA文件
def save_to_fasta(peps, output_file):
    with open(output_file, 'w') as f:
        for i, seq in enumerate(peps):
            f.write(f'>seq{i}\n')
            f.write(seq + '\n')

# 运行Clustal Omega生成多序列比对文件和距离矩阵
def run_clustalo(input_file, msa_output_file, output_dist_matrix):
    # Both Clustal calls read the same FASTA. A failed run must not reuse a
    # pre-existing alignment or matrix left by an earlier round.
    with TemporaryDirectory(dir=Path(msa_output_file).parent) as tmp:
        msa = Path(tmp) / "aligned.fasta"
        matrix = Path(tmp) / "distances.txt"
        for args, out in [(["-o", str(msa)], msa),
                          ([f"--distmat-out={matrix}", "--full"], matrix)]:
            try:
                subprocess.run(["clustalo", "-i", str(input_file), *args, "--force"],
                               check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
                               text=True, errors="replace")
            except FileNotFoundError as exc:
                raise RuntimeError("Clustal Omega executable 'clustalo' is missing from PATH") from exc
            except subprocess.CalledProcessError as exc:
                raise RuntimeError(f"Clustal Omega failed for {input_file}: {exc.stderr}") from exc
            if not out.is_file() or not out.stat().st_size:
                raise RuntimeError(f"Clustal Omega produced no {out.name} for {input_file}")
        msa.replace(msa_output_file)
        matrix.replace(output_dist_matrix)

# 读取Clustal Omega生成的距离矩阵文件
def load_distance_matrix(file, expected_count=None):
    """Read full distance profiles without materializing a Python list of N² floats."""
    with open(file, 'r') as f:
        size = int(f.readline().strip())
        if size <= 0 or (expected_count is not None and size != expected_count):
            raise ValueError(f"Wrong matrix size in {file}: expected {expected_count}, found {size}")
        matrix = np.empty((size, size), dtype=float)
        for row in range(size):
            fields = f.readline().split()
            if len(fields) != size + 1 or fields[0] != f"seq{row}":
                raise ValueError(f"Missing, incomplete or out-of-order row seq{row} in {file}")
            matrix[row] = fields[1:]
            if not np.isfinite(matrix[row]).all() or (matrix[row] < 0).any():
                raise ValueError(f"Invalid distances on row seq{row} in {file}")
        if any(line.strip() for line in f):
            raise ValueError(f"Extra distance rows in {file}")
    return matrix

# 计算距离矩阵并进行聚类
def cluster_peptides(peps, i, output_filename, n_clusters=10):
    if not 1 <= n_clusters <= len(peps):
        raise ValueError("Cluster count must be positive and cannot exceed the sample count")
    try:
        from sklearn.cluster import KMeans
    except ModuleNotFoundError as exc:
        raise ModuleNotFoundError("KMeans clustering requires scikit-learn and its dependencies") from exc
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
    distance_matrix = load_distance_matrix(dist_matrix_file, expected_count=len(peps))

    # Each row is one sequence's full distance profile (SI Algorithm 3).
    kmeans = KMeans(n_clusters=n_clusters)
    clusters = kmeans.fit_predict(distance_matrix)
    if len(np.unique(clusters)) != n_clusters:
        raise RuntimeError(f"KMeans did not produce {n_clusters} nonempty clusters")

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
    if n_per_cluster <= 0 or df.empty or df['Cluster'].isna().any():
        raise ValueError("Provide a positive sample count and nonempty, labeled clusters")
    counts = df['Cluster'].value_counts()
    short = counts[counts < n_per_cluster]
    if not short.empty:
        raise ValueError(f"Cannot sample {n_per_cluster} representatives without replacement. "
                         f"Undersized clusters: {short.to_dict()}")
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
        
        # Ensure a replacement attempt. The original residue is an allowed draw.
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
    
    # Flags identify the mutation procedure, including unchanged outputs.
    mutation_flags = [False] * len(selected_peps) + [True] * len(mutated_peps)
    
    return new_peps, mutation_flags
