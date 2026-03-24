#!/usr/bin/env python
# coding: utf-8

# In[1]:


import gzip
import argparse
import os, csv, sys
import io, textwrap, itertools
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from pathlib import Path
import pysam
import bisect
from typing import List, Dict, Any
csv.field_size_limit(sys.maxsize)


def csv_reader(handle, header=True, header_filter=True):
    """
    csv 读取器，适合大文件
    :param handle:
    :param header:
    :param header_filter: 返回结果是否去掉头
    :return:
    """
    handle = handle if isinstance(handle, io.TextIOWrapper) else open(handle, 'r')
    try:
        # data = csv.reader((line.replace('\0','') for line in data_initial), delimiter=",")
        # reader = csv.reader(handle)
        reader = csv.reader((line.replace('\0', '') for line in handle))
        cnt = 0
        for row in reader:
            cnt += 1
            if header and header_filter and cnt == 1:
                continue
            yield row
    except Exception:
        raise StopIteration
    finally:
        if not handle.closed:
            handle.close()


def csv_writer(dataset, handle, header):
    """
    csv 写，适合大文件
    :param dataset: 数据
    :param handle: 文件
    :param header: 头
    :return:
    """
    handle = handle if isinstance(handle, io.TextIOWrapper) else open(handle, 'w')
    try:
        writer = csv.writer(handle)
        if header:
            writer.writerow(header)
        for row in dataset:
            writer.writerow(row)
    except Exception as e:
        raise e
    finally:
        if not handle.closed:
            handle.close()


def fasta_reader(handle, width=None):
    """
    Reads a FASTA file, yielding header, sequence pairs for each sequence recovered 适合大文件
    args:
        :handle (str, Path, or file pointer) - fasta to read from
        :width (int or None) - formats the sequence to have max `width` character per line.
                               If <= 0, processed as None. If None, there is no max width.
    yields:
        :[header, sequence]: tuples
    returns:
        :None
    """
    FASTA_STOP_CODON = "*"

    handle = handle if isinstance(handle, io.TextIOWrapper) else open(handle, 'r')
    width = width if isinstance(width, int) and width > 0 else None
    try:
        header = None
        for is_header, group in itertools.groupby(handle, lambda line: line.startswith(">")):
            if is_header:
                header = group.__next__().strip()
            else:
                seq = ''.join(line.strip() for line in group).strip().rstrip(FASTA_STOP_CODON)
                if width is not None:
                    seq = textwrap.fill(seq, width)
                yield header, seq
    except Exception:
        raise StopIteration
    finally:
        if not handle.closed:
            handle.close()


def write_fasta(filepath, sequences):
    """
    write fasta file
    :param filepath: the save path
    :param sequences: fasta sequence(each item: [id, seq])
    :return:
    """

    if sequences:
        with open(filepath, "w") as output_handle:
            if len(sequences[0]) > 1 and isinstance(sequences[0][0], str):
                for row in sequences:
                    seq_id = row[0]
                    seq = row[1]
                    sequence = SeqRecord(Seq(seq, None), id=seq_id[1:] if seq_id and seq_id[0] == ">" else seq_id, description="")
                    SeqIO.write(sequence, output_handle, "fasta")
            else:
                for sequence in sequences:
                    SeqIO.write(sequence, output_handle, "fasta")

import argparse
parser = argparse.ArgumentParser(
    prog="Data Process",
    description="Data Process",
    epilog="Data Process"
)
parser.add_argument("--total_parts", help="total parts", type=int)
parser.add_argument("--part_idx", help="part idx", type=int)

args = parser.parse_args()

assert args.total_parts >= 1 and 1 <= args.part_idx <= args.total_parts

vcf_path_snp = "Your_SNP_file.vcf"
vcf_reader_snp = pysam.VariantFile(vcf_path_snp)
count_snp = 0
header_snp = None
for line in str(vcf_reader_snp.header).split("\n"):
    if line.startswith("#CHROM"):
        header_snp = line.split("\t")
sample_ids_snp = header_snp[9:]
sample_ids_snp = list(set(sample_ids_snp))

sample_ids_snp = sorted(sample_ids_snp) 

sample_ids_size = len(sample_ids_snp)
sample_ids_size_per_part = (sample_ids_size + args.total_parts - 1)//args.total_parts
cur_sample_ids_snp = sample_ids_snp[(args.part_idx - 1) * sample_ids_size_per_part: min(args.part_idx * sample_ids_size_per_part, len(sample_ids_snp))]

print("part/total: %d/%d, size: %d, samples: %d" % (args.part_idx, args.total_parts, len(cur_sample_ids_snp), len(sample_ids_snp)), flush=True)

fasta_path = "Your_genome_file.fa"
window_size = 3072


for sample_idx, target_sample_id in enumerate(cur_sample_ids_snp):
    filepath = "./processed_data/dataset_%s.csv" % target_sample_id
    if os.path.exists(filepath):
        print("%s exists.")
        continue
    data = {}
    sv_filepath = "./processed_data/processed_data_sv.csv"
    for r in csv_reader(sv_filepath):
        sample_id, chr_id, pos, sv_id, ref, alt, gt_string = r
        if sample_id != target_sample_id:
            continue
        if chr_id not in data:
            data[chr_id] = {}
            data[chr_id][sample_id] = []
        elif sample_id not in data[chr_id]:
            data[chr_id][sample_id] = []
        data[chr_id][sample_id].append(["sv", int(pos), gt_string])

    snp_filepath = "./processed_data/processed_data_snp.csv"
    for r in csv_reader(snp_filepath):
        sample_id, chr_id, pos, snp_id, ref, alt, gt_string = r
        if sample_id != target_sample_id:
            continue
        if chr_id not in data:
            data[chr_id] = {}
            data[chr_id][sample_id] = []
        elif sample_id not in data[chr_id]:
            data[chr_id][sample_id] = []
        data[chr_id][sample_id].append(["snp", int(pos), gt_string])


    # In[ ]:
    dataset = []
    fasta = pysam.FastaFile(fasta_path)
    for item1 in data.items():
        chr_id = item1[0]
        chromosome_seq = fasta[chr_id]
        chromosome_len = len(chromosome_seq)
        for item2 in item1[1].items():
            sample_id = item2[0]
            cur_data = item2[1]
            sorted_variants = sorted(cur_data, key=lambda x:x[1])
            num_variants = len(sorted_variants)
            if sorted_variants[-1][1] >= chromosome_len:
                raise ValueError(f"错误：变异位点 {sorted_variants[-1][1]} 超出染色体长度 {chromosome_len}。")
            sorted_positions_only = [v[1] for v in sorted_variants]
            variant_cursor = 0  # 指向下一个需要被覆盖的变异位点的索引
            # --- 2. 贪心选择循环 ---
            while variant_cursor < num_variants:
                # 确定本次迭代的“焦点变异位点”
                focal_variant_pos = sorted_variants[variant_cursor][1]

                # --- 3. 确定窗口起始位置的搜索范围 ---
                # 窗口 [start, start + window_size) 必须包含 focal_variant_pos
                # 所以 start <= focal_variant_pos < start + window_size
                # 这意味着: focal_variant_pos - window_size + 1 <= start <= focal_variant_pos

                min_start = max(0, focal_variant_pos - window_size + 1)
                # 确保窗口不会超出染色体末端
                max_start = min(focal_variant_pos, chromosome_len - window_size)

                if min_start > max_start:
                    # 这种情况可能发生在变异位点非常靠近染色体末端，无法形成一个完整的窗口来包含它
                    print(f"警告：无法为变异位点 {focal_variant_pos} 形成一个完整的窗口。跳过...")
                    # 移动到下一个变异位点，尝试从那里开始
                    variant_cursor += 1
                    continue

                # --- 4. 在搜索范围内寻找最佳起始位置 ---
                best_start_for_window = -1
                max_variants_in_window = 0

                for start in range(min_start, max_start + 1):
                    end = start + window_size

                    # 使用 bisect 高效计算 [start, end) 范围内的变异数量
                    # bisect_left 找到插入点，它们的差值就是范围内的元素数量
                    left_idx = bisect.bisect_left(sorted_positions_only, start)
                    right_idx = bisect.bisect_left(sorted_positions_only, end)

                    current_variant_count = right_idx - left_idx

                    if current_variant_count > max_variants_in_window:
                        max_variants_in_window = current_variant_count
                        best_start_for_window = start

                # 如果有多个start都能达到max_variants_in_window，这里会默认选择第一个遇到的（即最小的start）
                # 如果没有找到更好的，就使用min_start，确保至少能覆盖焦点变异
                if best_start_for_window == -1:
                    best_start_for_window = min_start

                # --- 5. 记录最佳窗口并更新状态 ---
                best_end = best_start_for_window + window_size
                window_sequence = chromosome_seq[best_start_for_window:best_end]

                # 再次使用bisect找到这个最佳窗口中具体包含哪些变异
                left_idx = bisect.bisect_left(sorted_positions_only, best_start_for_window)
                right_idx = bisect.bisect_left(sorted_positions_only, best_end)
                variants_in_this_window = sorted_variants[left_idx:right_idx]

                dataset.append(
                    [
                        sample_id,
                        chr_id, 
                        window_sequence, 
                        best_start_for_window,
                        best_end, 
                        len(variants_in_this_window), 
                        variants_in_this_window
                    ]
                )

                # --- 6. 移动光标到下一个未被覆盖的变异位点 ---
                # right_idx 是新窗口之后第一个变异的索引，所以我们从这里继续
                variant_cursor = right_idx
    print("done(%d/%d): %s" % (sample_idx + 1, len(cur_sample_ids_snp), target_sample_id), flush=True)
    csv_writer(
        dataset, 
        "./processed_data/dataset_%s.csv" % target_sample_id,
        header=["sample_id", "chr_id", "window_sequence", "best_start_for_window", "best_end", "num_variants_in_this_window", "variants_in_this_window"]
    )

