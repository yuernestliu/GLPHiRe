import random
import csv
import math

# Guard against an impossible pool or an unfillable template. Never return
# a partial candidate set or silently switch to a different sampling rule.
MAX_STALLED_DRAWS = 10000

def find_all(s, sub):
    len_s = len(s)
    subfoundALL = []
    i = 0
    while i < len_s:
        subfound = s.find(sub, i)
        if subfound == -1:
            return subfoundALL
        else:
            subfoundALL.append(subfound)
            i = subfound + 1
    return subfoundALL

def getLadderonAddress(strs, strs_lp, limitLadderonSize=None): # 找出每个梯元出现的位置
    ladderonAddress = {} # 记录所有ladderon的位置
    for ladderon in strs_lp.ladderonBook.keys():
        if (limitLadderonSize is None) or (len(ladderon) <= limitLadderonSize):
            ladderonAddress[ladderon] = []
            for str0 in strs:
                for i in find_all(str0, ladderon):
                    if i not in ladderonAddress[ladderon]:
                        ladderonAddress[ladderon].append(i)
    for ch, _ in strs_lp.POM[0]: # 处理最基本单元的位置
        ladderonAddress[ch] = []
        for str0 in strs:
            for i, thisletter in enumerate(str0):
                if thisletter == ch:
                    if i not in ladderonAddress[ch]:
                        ladderonAddress[ch].append(i)
    return ladderonAddress

def genNewPeptide(peptideLenRange, listLadderon, listProb, LadderonAddress, disp=True, extendedLength=2):
    """Stop at the first valid occupied span, then fill its internal gaps (SI Algorithm 2)."""
    minimum, maximum = peptideLenRange
    if not 0 < minimum <= maximum or extendedLength < 0:
        raise ValueError("Invalid sequence length range or template extension")

    def place(template):
        for _ in range(MAX_STALLED_DRAWS):
            fragment = random.choices(listLadderon, weights=listProb)[0]
            start = random.choice(LadderonAddress[fragment])
            end = start + len(fragment)
            # Retain overlap when the fragment covers at least one gap.
            if start >= 0 and end <= len(template) and '-' in template[start:end]:
                result = template[:start] + fragment + template[end:]
                if disp:
                    print(result)
                return result
        raise RuntimeError(f"No ladderon placement filled a gap in {MAX_STALLED_DRAWS} draws")

    template = '-' * (maximum + extendedLength)
    while len(template.strip('-')) < minimum:
        template = place(template)
    sequence = template.strip('-')
    if len(sequence) > maximum:
        raise ValueError("Fragment positions exceed the source length range")
    while '-' in sequence:
        sequence = place(sequence)
    return sequence

def genNewPips(PipPoolBook, peptides, N=10):
    newpips = []
    seen = set(peptides)
    stalled = 0
    while len(newpips) < N:  # 继续生成直到有N个不同的多肽序列
        temp = genNewPeptide(PipPoolBook[0], PipPoolBook[1], PipPoolBook[2], PipPoolBook[3], disp=False)
        if temp not in seen:
            seen.add(temp)
            newpips.append(temp)
            stalled = 0
        else:
            stalled += 1
            if stalled >= MAX_STALLED_DRAWS:
                raise RuntimeError(f"Only {len(newpips)}/{N} distinct candidates after "
                                   f"{stalled} consecutive duplicate draws")

    return newpips 

# 从CSV文件中读取peptides和分数，并返回两个列表
def readCSVtoPeptides(csv_file):
    with open(csv_file, mode='r', encoding='utf-8-sig', newline='') as file:
        reader = csv.DictReader(file)
        if not {'Peptides', 'Score'}.issubset(reader.fieldnames or []):
            raise ValueError(f"{csv_file} requires Peptides and Score columns")
        peptides, scores = [], []
        for row in reader:
            seq = (row['Peptides'] or '').strip()
            if not seq or '-' in seq or any(c.isspace() for c in seq):
                raise ValueError(f"{csv_file} line {reader.line_num} has an empty or gapped sequence")
            peptides.append(seq)
            try:
                scores.append(int(row['Score']))
            except (TypeError, ValueError) as exc:
                raise ValueError(f"{csv_file} line {reader.line_num} requires an integer Score") from exc
    if not peptides:
        raise ValueError(f"{csv_file} contains no sequences")
    return peptides, scores

# 计算每个梯元的加权得分
def calculateLadderonScores(peptides, scores, strs_lp, limitLadderonSize=None):
    ladderonScores = {}
    for ladderon in strs_lp.ladderonBook.keys():
        if (limitLadderonSize is None) or (len(ladderon) <= limitLadderonSize):
            totalScore = 0
            totalCount = 0
            # 遍历所有序列，对于序列中的每个梯元，使用其出现的频率和序列的评分计算加权得分
            for i, peptide in enumerate(peptides):
                count = peptide.count(ladderon)
                if count > 0:
                    totalScore += count * scores[i]
                    totalCount += count
            if totalCount > 0:
                ladderonScores[ladderon] = totalScore / totalCount

    # 处理最基本的单个字符梯元
    for ch, _ in strs_lp.POM[0]:
        totalScore = 0
        totalCount = 0
        for i, peptide in enumerate(peptides):
            count = peptide.count(ch)
            if count > 0:
                totalScore += count * scores[i]
                totalCount += count
        if totalCount > 0:
            ladderonScores[ch] = totalScore / totalCount

    return ladderonScores

# 获取PipPoolBook，包括加权得分调整后的listProb
def getPipPoolBookWithScores(peptides, scores, limitLadderonSize=None):
    if not peptides or len(peptides) != len(scores):
        raise ValueError("Supply one score per peptide in a nonempty pool")
    if any(not entry or '-' in entry for entry in peptides):
        raise ValueError("The source pool contains an empty or gapped sequence")
    if any(not math.isfinite(s) or s < 0 for s in scores) or not any(scores):
        raise ValueError("Sampling scores must be finite, nonnegative and not all zero")
    try:
        from glphire_supply import ladderpath as lp
    except ModuleNotFoundError as exc:
        raise ModuleNotFoundError(f"Missing ladderpath dependency: {exc.name}. See README.md") from exc
    minLen = min(len(peptide) for peptide in peptides)
    maxLen = max(len(peptide) for peptide in peptides)
    peptideLenRange = (minLen, maxLen)
    strs_lp = lp.ladderpath(peptides, CalPOM=True)
    LadderonAddress = getLadderonAddress(peptides, strs_lp, limitLadderonSize)

    listLadderon, listProb = [], []
    ladderonScores = calculateLadderonScores(peptides, scores, strs_lp, limitLadderonSize)

    for pom in strs_lp.POM:
        for ladderon, multi in pom:
            if (limitLadderonSize is None) or (len(ladderon) <= limitLadderonSize):
                listLadderon.append(ladderon)
                # 使用原始得分而不进行标准化
                rawScore = ladderonScores[ladderon]
                listProb.append(rawScore * multi * len(ladderon))

    if not any(listProb) or any(w < 0 or not math.isfinite(w) for w in listProb):
        raise ValueError("Cannot sample from the resulting ladderon weights")
    return (peptideLenRange, listLadderon, listProb, LadderonAddress)
