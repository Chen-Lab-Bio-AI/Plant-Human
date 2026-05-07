import math
import csv
import pandas
import torch
import numpy as np
from scipy.spatial.distance import euclidean


f = open(r'results_test.csv', 'r')  # 推理结果文件
reader = csv.reader(f)
next(reader, None)  # 跳过第一行（通常是标题行）

num_read = 0
data = {}
for row in reader:
    num_read += 1
    print(num_read)

    seq_id, seq, variant, top1_prob, top1_label, top4_probs, top4_labels, ground_truth = row

    rs, chr, start, end ,n = seq_id.split("_")
    start = int(start)+1   # 0 base -> 1 base

    window = chr + '_' + str(start) + '_' + end
    if window not in data:
        data[window] = {}

    if n == '3':
        sv_num = 0
        weight_tensor = torch.load(f'attention_pooling_scores/{seq_id}_matrix_attention_pooling_scores.pt', weights_only=True)
        weight_list = weight_tensor.tolist()[1:-1]
        rs_weight = {}
        for i in range(len(variant)):
            if variant[i] == '3':
                weight = weight_list[i]
                rs = chr +':'+ str(start+i)
                rs_weight[rs] = weight
                sv_num += 1
        rs_sort_by_weight = sorted(rs_weight, key=rs_weight.get, reverse=True)
        max_weight_rs =  rs_sort_by_weight[0]

        logits_tensor = torch.load(f'logits/{seq_id}_logit.pt',  weights_only=True)
        logits_list = logits_tensor.tolist()
        logits_list = sorted(logits_list, reverse=True)

        mut_dict = dict(zip(eval(top4_labels), logits_list))
        mut_dict['mut_lable'] = top1_label
        mut_dict['max_weight_rs'] = max_weight_rs
        data[window]['3'] = mut_dict


    elif n == '0' :
        logits_tensor = torch.load(f'logits/{seq_id}_logit.pt', weights_only=True)
        logits_list = logits_tensor.tolist()
        logits_list = sorted(logits_list, reverse=True)

        ref_dict = dict(zip(eval(top4_labels), logits_list))
        ref_dict['ref_lable'] = top1_label
        data[window]['0'] = ref_dict


data2 = []
for window in data:
    info = data[window]
    t = [window,
        info['3']['mut_lable'],
        info['3']['Wild'],info['3']['Mix'],info['3']['Highland'],info['3']['Lowland'],
        info['0']['ref_lable'],
        info['0']['Wild'], info['0']['Mix'], info['0']['Highland'],info['0']['Lowland'] ]

    eco_change = info['0']['ref_lable'] + '->' + info['3']['mut_lable']

    x = np.array([info['3']['Wild'], info['3']['Mix'], info['3']['Highland'], info['3']['Lowland']])
    y = np.array([info['0']['Wild'], info['0']['Mix'], info['0']['Highland'], info['0']['Lowland']])
    dist = euclidean(x, y)

    t.append(eco_change)
    t.append(info['3']['max_weight_rs'])
    t.append(dist)

    data2.append(t)

columns=[f'基因区间','突变生态型','突变Wild_l','突变Mix_l','突变Highland_l','突变Lowland_l',
         '参考生态型','参考Wild_l','参考Mix_l','参考Highland_l','参考Lowland_l'
         ,'生态型变化','最大权重位点','欧几里得距离']
df = pandas.DataFrame(data2, columns=columns)
df.to_excel('欧几里得距离.xlsx', index=False)

