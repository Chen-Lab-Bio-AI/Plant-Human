import gzip
import argparse
import os, csv, sys
import io, textwrap, itertools
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from pathlib import Path
import pysam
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
                    
                    
fasta_path = "Your_genome_file.fa"
fasta_reader = pysam.FastaFile(fasta_path)
vcf_path_snp = "Your_SNP_file.vcf"
vcf_path_sv = "Your_SV_file.vcf"
# 输出文件夹
OUTPUT_DIR = './processed_data/' 
os.makedirs(OUTPUT_DIR, exist_ok=True)

if os.path.exists():
    print("%s exists." % os.path.join(OUTPUT_DIR, "processed_data_snp.csv"))
else:
    vcf_reader_snp = pysam.VariantFile(vcf_path_snp)
    count_snp = 0
    header_snp = None
    for line in str(vcf_reader_snp.header).split("\n"):
        if line.startswith("#CHROM"):
            header_snp = line.split("\t")
    sample_ids_snp = header_snp[9:]
    header_snp = header_snp[:9]
    print("Header SNP:")
    print(header_snp)
    print("Samples SNP: %d" % len(sample_ids_snp))

    data_snp = []

    for record in vcf_reader_snp:
        chr_id = record.chrom
        pos = record.pos - 1
        snp_id = record.id
        ref = record.ref
        alt = record.alts
        items = record.samples
        for sample_id in sample_ids_snp:
            try:
                # 访问特定样本的数据
                sample = record.samples[sample_id]
                # 提取 'GT' 字段的值
                # sample['GT'] 返回的是一个元组，例如 (1, 1) 或 (0, 0)
                gt_tuple = sample['GT']

                # 为了得到你想要的 "1/1" 或 "0/0" 格式的字符串，我们需要手动拼接
                # sample.phased 检查分隔符是 '|' (True) 还是 '/' (False)
                separator = '|' if sample.phased else '/'
                gt_string = separator.join(map(str, gt_tuple))
                if gt_string in ['0/1', '1/0', '1/1']:
                    data_snp.append([sample_id, chr_id, pos, snp_id, ref, alt, gt_string])
            except KeyError:
                # 如果某个样本在该行没有数据，或者该行没有 'GT' 字段
                # genotypes[sample_id] = "./."
                print(f"  注意：在位点 {record.chrom}:{record.pos - 1}, 样本 '{sample_id}' 或其 GT 值缺失。")

    csv_writer(
        data_snp, 
        os.path.join(OUTPUT_DIR, "processed_data_snp.csv"), 
        header=["sample_id", "chr_id", "pos", "id", "ref", "alt", "gt"]
    )

if os.path.exists(os.path.join(OUTPUT_DIR, "processed_data_sv.csv")):
    print("%s exists." % os.path.join(OUTPUT_DIR, "processed_data_sv.csv"))
else:
    vcf_reader_sv = pysam.VariantFile(vcf_path_sv)
    count_sv = 0
    header_sv = None
    for line in str(vcf_reader_sv.header).split("\n"):
        if line.startswith("#CHROM"):
            header_sv = line.split("\t")
    sample_ids_sv = header_sv[9:]
    header_sv = header_sv[:9]
    print("Header SV:")
    print(header_sv)
    print("Samples SV: %d" % len(sample_ids_sv))

    data_sv = []

    for record in vcf_reader_sv:
        chr_id = record.chrom
        pos = record.pos - 1
        sv_id = record.id
        ref = record.ref
        alt = record.alts
        items = record.samples
        for sample_id in sample_ids_sv:
            try:
                # 访问特定样本的数据
                sample = record.samples[sample_id]
                # 提取 'GT' 字段的值
                # sample['GT'] 返回的是一个元组，例如 (1, 1) 或 (0, 0)
                gt_tuple = sample['GT']

                # 为了得到你想要的 "1/1" 或 "0/0" 格式的字符串，我们需要手动拼接
                # sample.phased 检查分隔符是 '|' (True) 还是 '/' (False)
                separator = '|' if sample.phased else '/'
                gt_string = separator.join(map(str, gt_tuple))
                if gt_string in ['0/1', '1/0', '1/1']:
                    data_sv.append([sample_id, chr_id, pos, sv_id, ref, alt, gt_string])
            except KeyError:
                # 如果某个样本在该行没有数据，或者该行没有 'GT' 字段
                # genotypes[sample_id] = "./."
                print(f"  注意：在位点 {record.chrom}:{record.pos - 1}，样本 '{sample_id}' 或其 GT 值缺失。")
    csv_writer(
        data_sv, 
        os.path.join(OUTPUT_DIR, "processed_data_sv.csv"), 
        header=["sample_id", "chr_id", "pos", "id", "ref", "alt", "gt"]
    )
