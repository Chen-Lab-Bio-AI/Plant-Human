import pandas as pd

df = pd.read_csv("Your_label_file.txt", sep="\t", header=0)
print("\n--- 读取到altitude-label info ---")
print(df)

df = df[["Sample", "Altitude_type"]]
df = df[~df["Altitude_type"].isnull()]

# 统计每个label的数量
label_stats = df['Altitude_type'].value_counts()

print("\n--- label_stats ---")
print(label_stats)

output_filename_df = './labels/Altitude_type.csv'

df.to_csv(output_filename_df, index=False, encoding='utf-8-sig')

print(f"\nDataFrame已保存到 '{output_filename_df}'。")

import os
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


def csv_writer(dataset, handle, header, append=False):
    '''
    csv 写，适合大文件
    :param dataset: 数据
    :param handle: 文件
    :param header: 头
    :param append:
    :return:
    '''
    handle = handle if isinstance(handle, io.TextIOWrapper) else open(handle, 'a+' if append else 'w')
    try:
        writer = csv.writer(handle)
        if header and not append:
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
        :handle (str, pathliob.Path, or file pointer) - fasta to read from
        :width (int or None) - formats the sequence to have max `width` character per line.
                               If <= 0, processed as None. If None, there is no max width.
    yields:
        :(header, sequence) tuples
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
    except Exception as e:
        raise StopIteration
    finally:
        if not handle.closed:
            handle.close()


def write_fasta(filepath, sequences):
    '''
    write fasta file
    :param filepath: savepath
    :param sequences: fasta sequence(each item: [id, seq])
    :return:
    '''
    if sequences:
        with open(filepath, "w") as output_handle:
            if len(sequences[0]) > 1 and isinstance(sequences[0][0], str):
                for row in sequences:
                    seq_id = row[0]
                    seq = row[1]
                    sequence = SeqRecord(
                        Seq(seq, None),
                        id=seq_id[1:] if seq_id and seq_id[0] == ">" else seq_id,
                        description=""
                    )
                    SeqIO.write(sequence, output_handle, "fasta")
            else:
                for sequence in sequences:
                    SeqIO.write(sequence, output_handle, "fasta")


def get_flag_seq_merged(seq_start, seq, variants):
    seq_start = int(seq_start)
    new_seq = ["0"] * len(seq)
    variants = eval(variants)
    for variant in variants:
        variant_level, variant_pos, variant_type = variant
        variant_pos = int(variant_pos)
        variant_pos = variant_pos - seq_start
        assert 0 <= variant_pos < len(seq)
        if variant_level == "snp" and variant_type == "0/1":
            new_seq[variant_pos] = "1"
        elif variant_level == "snp" and variant_type == "1/0":
            new_seq[variant_pos] = "2"
        elif variant_level == "snp" and variant_type == "1/1":
            new_seq[variant_pos] = "3"
        elif variant_level == "sv" and variant_type == "0/1":
            new_seq[variant_pos] = "4"
        elif variant_level == "sv" and variant_type == "1/0":
            new_seq[variant_pos] = "5"
        elif variant_level == "sv" and variant_type == "1/1":
            new_seq[variant_pos] = "6"
        else:
            print(variant_level, variant_type)
    return "".join(new_seq)


def get_flag_seq(seq_start, seq, variants, selected_variant_level):
    seq_start = int(seq_start)
    new_seq = ["0"] * len(seq)
    variants = eval(variants)
    for variant in variants:
        variant_level, variant_pos, variant_type = variant
        if variant_level != selected_variant_level:
            continue
        variant_pos = int(variant_pos)
        variant_pos = variant_pos - seq_start
        assert 0 <= variant_pos < len(seq)
        if variant_type == "0/1":
            new_seq[variant_pos] = "1"
        elif variant_type == "1/0":
            new_seq[variant_pos] = "2"
        elif variant_type == "1/1":
            new_seq[variant_pos] = "3"
        else:
            print(variant_level, variant_type)
    return "".join(new_seq)


selected_variant_level = "sv"
dataset = {}
raw_data_dir = "processed_data"
for row in df.itertuples():
    sample_id, label = row[1], row[2]

    filename = "dataset_" + sample_id + ".csv"
    filepath = os.path.join(raw_data_dir, filename)
    if os.path.exists(filepath):
        print(filepath)
        for item in csv_reader(filepath):
            sample_id, chr_id, window_seq, best_start_for_window, best_end, num_variants_in_this_window, variants_in_this_window = item
            flag_seq = get_flag_seq(best_start_for_window, window_seq, variants_in_this_window,
                                    selected_variant_level=selected_variant_level)
            unique_flag = window_seq + "_" + flag_seq
            if unique_flag not in dataset:
                dataset[unique_flag] = set()
            dataset[unique_flag].add(label)

new_dataset = []
for row in df.itertuples():
    sample_id, label = row[1], row[2]
    filename = "dataset_" + sample_id + ".csv"
    filepath = os.path.join(raw_data_dir, filename)
    if os.path.exists(filepath):
        print(filepath)
        for item in csv_reader(filepath):
            sample_id, chr_id, window_seq, best_start_for_window, best_end, num_variants_in_this_window, variants_in_this_window = item
            flag_seq = get_flag_seq(best_start_for_window, window_seq, variants_in_this_window, selected_variant_level=selected_variant_level)
            unique_flag = window_seq + "_" + flag_seq
            if len(dataset[unique_flag]) == 1:
                new_sample_id = "%s_%s_%s_%s" % (sample_id, chr_id, best_start_for_window, best_end)
                new_dataset.append([new_sample_id, "gene", window_seq, flag_seq, label])

print(len(new_dataset))

total = 0
for item in dataset.items():
    total += len(item[1])
print(total)

stats = {}
for item in new_dataset:
    sample_id = item[0].split("_")[0]
    if sample_id not in stats:
        stats[sample_id] = 0
    stats[sample_id] += 1
print(stats)

import random
random.seed(1221)

# 随机划分数据集
seq_ids = set()
seqs = set()
fasta = {}
data = {}
labels = set()
label_stats = {}
for item in new_dataset:
    strs = item[0].split("_")
    sample_id = strs[0]
    seq_id = "_".join(strs[1:])
    if sample_id not in data:
        data[sample_id] = []
    data[sample_id].append(item)
    labels.add(item[-1])
    if item[-1] not in label_stats:
        label_stats[item[-1]] = 0
    label_stats[item[-1]] += 1
    fasta[seq_id] = item[2]
    seq_ids.add(seq_id)
    seqs.add(item[2])
labels = list(labels)
label_index_stats = {}
for item in label_stats.items():
    label_index_stats[labels.index(item[0])] = item[1]
print("labels:")
print(labels)
print("label_stats:")
print(label_stats)
print("label_index_stats:")
print(label_index_stats)
print("fasta: %d" % len(fasta))
print("seq_ids: %d" % len(seq_ids))
print("seqs: %d" % len(seqs))

ratio = 0.1
train = []
val = []
test = []
for item in data.items():
    cur_data = item[1]
    cur_data = [[*r[:-1], labels.index(r[-1])]for r in cur_data]
    for _ in range(10):
        random.shuffle(cur_data)
    val_size = int(len(cur_data) * ratio)
    val.extend(cur_data[:val_size])
    test.extend(cur_data[val_size: val_size + val_size])
    train.extend(cur_data[val_size + val_size: ])
print("labels: %d" % len(labels))
print("train: %d, val: %d, test: %d" % (len(train), len(val), len(test)))


dataset_name = "%s" % selected_variant_level.upper()
dataset_type = "gene"
task_type = "multi_class"
save_dirpath = "./dataset/%s/%s/%s" % (dataset_name, dataset_type, task_type)
if os.path.exits(save_dirpath):
    print("%s exists, please check whether the  dataset info is error?")
else:
    train_set_save_dirpath = os.path.join(save_dirpath, "train")
    if not os.path.exists(train_set_save_dirpath):
        os.makedirs(train_set_save_dirpath)
    print("train_set: %d" % len(train))
    for _ in range(10):
        random.shuffle(train)
    csv_writer(train, os.path.join(train_set_save_dirpath, "train.csv"), header=["seq_id", "seq_type", "seq", "variant_list", "label"])

    val_set_save_dirpath = os.path.join(save_dirpath, "val")
    if not os.path.exists(val_set_save_dirpath):
        os.makedirs(val_set_save_dirpath)
    print("val_set: %d" % len(val))
    csv_writer(val, os.path.join(val_set_save_dirpath, "val.csv"), header=["seq_id", "seq_type", "seq", "variant_list", "label"])

    test_set_save_dirpath = os.path.join(save_dirpath, "test")
    if not os.path.exists(test_set_save_dirpath):
        os.makedirs(test_set_save_dirpath)
    print("test_set: %d" % len(test))
    csv_writer(test, os.path.join(test_set_save_dirpath, "test.csv"), header=["seq_id", "seq_type", "seq", "variant_list", "label"])

    csv_writer([[v] for v in labels], os.path.join(save_dirpath, "label.txt"), header=["label"])

    fasta = [[item[0], item[1]]for item in fasta.items()]
    write_fasta(os.path.join(save_dirpath, "all_seqs.fasta"), fasta)

total = len(fasta)
per_size = (total + 3)//4
write_fasta(os.path.join(save_dirpath, "all_seqs_01_04.fasta"), fasta[0: per_size])
write_fasta(os.path.join(save_dirpath, "all_seqs_02_04.fasta"), fasta[per_size: 2 * per_size])
write_fasta(os.path.join(save_dirpath, "all_seqs_03_04.fasta"), fasta[2 * per_size: 3 * per_size])
write_fasta(os.path.join(save_dirpath, "all_seqs_04_04.fasta"), fasta[3 * per_size: ])




