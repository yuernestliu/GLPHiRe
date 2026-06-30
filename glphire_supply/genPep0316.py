from glphire_supply import ladderpath as lp
import random
import csv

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

def getLadderonAddress(strs, strs_lp, limitLadderonSize=None): # 找出每个梯元出现的位置
    ladderonAddress = {} # 记录所有ladderon的位置
    for ladderon in strs_lp.ladderonBook.keys():
        if (limitLadderonSize is None) or (len(ladderon) <= limitLadderonSize): # 设置最大梯元!!!---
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
    # 确定初始化字符串的长度
    maxPeptideLen = max(peptideLenRange) + extendedLength
    newPeptide = '-' * maxPeptideLen  # 初始化一个较长的字符串
    currentLen = 0

    # 存储所有生成的多肽序列
    potentialPeptides = []

    # 不再使用 maxAttempts，而是使用 currentLen 来控制循环
    while currentLen < max(peptideLenRange):
        toAdd = random.choices(listLadderon, weights=listProb)[0]  # 根据prob选择梯元
        toPut = random.choice(LadderonAddress[toAdd])  # 选择位置，放入梯元
        countQ = newPeptide.count('-', toPut, toPut + len(toAdd)) # 计算从toput开始，梯元的长度内，有多少个空位

        if countQ > 0: # 检查是否有足够的空位进行覆盖
            if disp:
                print(newPeptide)
            # 用梯元替换原位置的字符
            newPeptide = newPeptide[:toPut] + toAdd + newPeptide[toPut + len(toAdd):]

            # 更新 currentLen 为从第一个非 '-' 字符到最后一个非 '-' 字符的距离
            firstNonDash = next((i for i, ch in enumerate(newPeptide) if ch != '-'), -1)
            lastNonDash = next((i for i, ch in enumerate(reversed(newPeptide)) if ch != '-'), -1)
            lastNonDash = len(newPeptide) - 1 - lastNonDash if lastNonDash != -1 else -1
            currentLen = (lastNonDash - firstNonDash + 1) if firstNonDash != -1 else 0

            # 检查生成的多肽是否在指定的长度范围内
            if peptideLenRange[0] <= currentLen <= peptideLenRange[1]:
                potentialPeptides.append(newPeptide)  # 添加到潜在序列列表中

    # 选择一个满足条件的多肽序列
    if potentialPeptides:
        if disp:
            print('Potential: ', potentialPeptides)
        
        selectedPeptide = random.choice(potentialPeptides)
        # 移除序列前后的 “-”
        selectedPeptide = selectedPeptide.strip('-') # .strip() 方法只能移除前后的字符，不能移除中间的字符

        # 检查并填充剩余的 '-' 字符
        while '-' in selectedPeptide:
            toAdd = random.choices(listLadderon, weights=listProb)[0]
            toPut = random.choice(LadderonAddress[toAdd])
            countQ = selectedPeptide.count('-', toPut, toPut + len(toAdd))
            if countQ > 0:
                selectedPeptide = selectedPeptide[:toPut] + toAdd + selectedPeptide[toPut + len(toAdd):]
                if disp:
                    print(selectedPeptide)

        return selectedPeptide
    
    else:
        print('No peptide generated!')
        return None

def genNewPips(PipPoolBook, peptides, N=10):
    newpips = []
    while len(newpips) < N:  # 继续生成直到有N个不同的多肽序列
        temp = genNewPeptide(PipPoolBook[0], PipPoolBook[1], PipPoolBook[2], PipPoolBook[3], disp=False)
        if temp not in newpips and temp not in peptides:  # 检查新生成的多肽是否是唯一的
            newpips.append(temp)

    return newpips 

# 从CSV文件中读取peptides和分数，并返回两个列表
def readCSVtoPeptides(csv_file):
    with open(csv_file, mode='r', encoding='utf-8') as file:
        reader = csv.DictReader(file)
        peptides, scores = [], []
        for row in reader:
            peptides.append(row['Peptides'])
            scores.append(int(row['Score']))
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
    minLen = min(len(peptide) for peptide in peptides)
    maxLen = max(len(peptide) for peptide in peptides)
    peptideLenRange = (minLen, maxLen)
    strs_lp = lp.ladderpath(peptides, CalPOM=True)
    LadderonAddress = getLadderonAddress(peptides, strs_lp, limitLadderonSize)

    listLadderon, listProb = [], []
    ladderonScores = calculateLadderonScores(peptides, scores, strs_lp)

    for pom in strs_lp.POM:
        for ladderon, multi in pom:
            if (limitLadderonSize is None) or (len(ladderon) <= limitLadderonSize):
                listLadderon.append(ladderon)
                # 使用原始得分而不进行标准化
                rawScore = ladderonScores.get(ladderon, 0)
                listProb.append(rawScore * multi * len(ladderon))

    return (peptideLenRange, listLadderon, listProb, LadderonAddress)
         # listLadderon: the list of all ladderons, get from pipPool. ['W', 'QL', 'RLA'...]
         # listProb: the probability being taken for new pip, by !!! user defined !!! method. [2,6,8...]
         # LadderonAddress: the position of each ladderon can be. {'AGDEFE': [11], 'RIGDE': [10], ...}
