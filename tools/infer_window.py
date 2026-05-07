# -*- coding: utf-8 -*-

import os,random
import pysam
import pandas

fasta_path = "505.chr.fa"  # 参考基因组
fasta = pysam.FastaFile(fasta_path)

def rs2infer_3072_mid(sample,rs,genetype):
    """
    根据位点创建3072bp窗口，变异位点在窗口中间
    :param sample: 样本id
    :param rs: 变异位点
    :param genetype: 基因型 ，1 or 3
    :return:  可直接输入给模型的推理字符串
    """

    Chr, pos = rs.split(':')
    pos = int(pos)                # 1 base
    chromosome_seq = fasta[Chr]

    half_len = int(3072/2)
    start = pos - half_len    # 1 -> 0 base
    end = pos + half_len
    ref_sequence = chromosome_seq[start : end]

    alt = '0'*(half_len-1)+str(genetype)+'0'*half_len
    infer_str = f'{sample}_{Chr}_{start}_{end}-{genetype},gene,{ref_sequence},{alt},0'
    return  infer_str


def rs2infer_3072_assign(sample,rs,genetype,index):
    """
    根据位点创建3072bp窗口，可自定义变异位点在窗口位置
    :param sample: 样本id
    :param rs: 变异位点
    :param genetype: 基因型 ，1 or 3
    :param index:变异位点在窗口索引
    :return:  可直接输入给模型的推理字符串
    """
    Chr, pos = rs.split(':')
    pos = int(pos)                # 1 base
    chromosome_seq = fasta[Chr]

    start = pos - index - 1    # 1 -> 0 base
    end = pos + (3072-index) -1
    ref_sequence = chromosome_seq[start : end]

    alt = ['0'] * 3072
    alt[index] = str(genetype)
    alt=''.join(alt)

    infer_str = f'{sample}_{Chr}_{start}_{end}-{genetype}-{index},gene,{ref_sequence},{alt},0'
    return  infer_str


def rs2infer_assign_min(sample,rs,genetype,index,length):
    """
    根据位点创建窗口，可自定义窗口长度, 变异位点在窗口中间
    :param sample: 样本id
    :param rs: 变异位点
    :param genetype: 基因型 ，1 or 3
    :param index:变异位点在窗口索引
    :param length: 窗口长度
    :return:  可直接输入给模型的推理字符串
    """

    Chr, pos = rs.split(':')
    pos = int(pos)                # 1 base
    chromosome_seq = fasta[Chr]

    start = pos - index - 1    # 1 -> 0 base
    end = pos + (length-index) -1
    ref_sequence = chromosome_seq[start : end]

    alt = ['0'] * length
    alt[index] = str(genetype)
    alt=''.join(alt)

    infer_str = f'{sample}_{Chr}_{start}_{end}_{genetype}_{index}_{length},gene,{ref_sequence},{alt},0'
    return  infer_str


def rs2infer_assign_assign(sample,rs,genetype,up,down):
    """
    根据位点创建窗口，可自定义变异位点上下文长度
    :param sample: 样本id
    :param rs: 变异位点
    :param genetype: 基因型 ，1 or 3
    :param up:变异位点上文长度
    :param down:变异位点下文长度
    :return:  可直接输入给模型的推理字符串
    """

    Chr, pos = rs.split(':')
    pos = int(pos)                # 1 base
    chromosome_seq = fasta[Chr]

    start = pos - up    # 1 -> 0 base
    end = pos + down
    ref_sequence = chromosome_seq[start : end]

    alt = ['0'] * (up+down)
    alt[up-1] = str(genetype)
    alt=''.join(alt)

    infer_str = f'{sample}_{Chr}_{start}_{end}_{genetype}_{up-1},gene,{ref_sequence},{alt},0'
    return  infer_str


print('seq_id,seq_type,seq,variant_list,label')
for i in [['JQ001', 'Chr3B:12345'],['JQ050', 'Chr4A:54321']]:
    print(rs2infer_3072_mid(i[0], i[1], 1))

















