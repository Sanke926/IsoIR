# -*- coding: utf-8 -*-
import json
import time, datetime
import ast  # 用于解析字符串为列表
import pysam
from collections import defaultdict
import pandas as pd
import os
import argparse

parser = argparse.ArgumentParser()  # create a parser

# 添加命令行参数
parser.add_argument('bam_file', help="The input BAM file.")

parser.add_argument('-o', '--output_folder',
                    help="An existing output directory, including a trailing slash.")

parser.add_argument('-g', '--group_txt',
                    help="The output file of divide2group.py. If you don't have this file, please run "
                         "python divide2group.py ./gtf_file ./introns_d.bed ./introns_i.bed --output_folder ./ "
                         "--output_file ./divide2group.txt")

parser.add_argument('-e', '--expression_file',
                    help="Path to the expression file (output from Salmon). If you don't have this file, "
                         "please run Salmon quantification on your RNA-seq data to generate this file. ")

parser.add_argument('--iread_output',
                    help="Path to the iread output file, which contains the iread results for the BAM file.")

args = parser.parse_args()
bam_name = ''
# 获取gtf文件路径/文件名
if not args.bam_file:
    print('Please input bam file file!')
    exit()
else:
    bam_name = args.bam_file

# 判断并赋值 expression_file
expression_file = ''
if not args.expression_file:
    print('Please input expression file!')
    exit()
else:
    expression_file = args.expression_file

# 判断并赋值 group_txt
group_txt = ''
if not args.group_txt:
    print('Please input group text file!')
    exit()
else:
    group_txt = args.group_txt

# 判断并赋值 output_folder
output_folder = ''
if not args.output_folder:
    print('Run without given output folder.')

else:
    output_folder = args.output_folder

# 判断并赋值 iread_output
iread_output = ''
if not args.iread_output:
    print('Please input iread output file!')
    exit()
else:
    iread_output = args.iread_output

# 获取纯净版文件名
pure_file_name = bam_name.split('/')[-1].split('.bam')[0]
# print(pure_file_name)
bambed = './data/tmp/' + pure_file_name + '_bambed.bed'

time_s = datetime.datetime.now()


# print('start at ' + str(time_s))


# 定义一个格式化打印字典的函数


def pretty_print_dict(dict_to_print: dict):
    # 使用json.dumps以缩进方式格式化输出
    print(json.dumps(dict_to_print, indent=4))


# 先根据用户输入的gtf文件运行gtftools进行分组？
# 假定exon intron i d 文件都存在
# 或许可以直接把分好的组放到项目内部（divide2group）

def build_helper_dict(group_dict):
    """
    构建一个辅助字典，用于加速匹配过程。
    在 helper_dict 中，按 chr_id 分组，key 为 (low, high) 范围，value 是符合条件的
    (introns_i_sp, introns_sp) 的列表。
    """
    helper_dict = {}

    # 遍历原始字典
    for chr_id, chr_data in group_dict.items():
        # 为每个染色体创建一个子字典
        if chr_id not in helper_dict:
            helper_dict[chr_id] = {}

        for introns_i_sp, introns_data in chr_data.items():
            # 遍历每个 introns_sp 对应的转录本数据
            for introns_sp, sp_data in introns_data["introns_sp_to_info"].items():
                # 计算 introns_sp 的前后坐标
                low = int(introns_sp.split('-')[0])  # 前一个坐标
                high = int(introns_sp.split('-')[1])  # 后一个坐标

                # 将这些坐标与对应的 introns_sp 存入 helper_dict
                if (low, high) not in helper_dict[chr_id]:
                    helper_dict[chr_id][(low, high)] = []

                helper_dict[chr_id][(low, high)].append((introns_i_sp, introns_sp))  # 保存标准内含子坐标、具体内含子坐标
    return helper_dict


updated = 0


def update_junction_read(group_dict, region_list, helper_dict, chr_id):
    global updated
    # 遍历 region_list，进行匹配
    for region in region_list:
        skip_low, skip_high = region

        matched = False  # 用于标识是否已经找到匹配的分组
        # 查找符合条件的 (low, high) 允许浮动 ±1 或者相等
        for delta_low in [0, -1, 1]:  # low 允许浮动 ±1 或者相等
            if matched:
                break
            for delta_high in [0, -1, 1]:  # high 允许浮动 ±1 或者相等
                if matched:
                    break
                # 计算浮动范围
                low_to_check = skip_low + delta_low
                high_to_check = skip_high + delta_high

                # 根据传入的 chr_id 查找符合条件的 (low_to_check, high_to_check)
                if chr_id in helper_dict and (low_to_check, high_to_check) in helper_dict[chr_id]:
                    # 获取匹配的所有 introns_sp
                    for introns_i_sp, introns_sp in helper_dict[chr_id][(low_to_check, high_to_check)]:
                        if not matched:  # 只匹配第一个找到的分组
                            # 在原字典中找到对应的项，并更新 junction_read
                            group_dict[chr_id][introns_i_sp]["introns_sp_to_info"][introns_sp]["junction_read"] += 1
                            matched = True  # 标记已找到匹配
                            updated += 1
                            break  # 匹配成功后跳出，确保每个region只匹配一次


# 初始化分组大字典
group_dict = defaultdict(lambda: defaultdict(lambda: {
    "introns_sp_to_info": {},
    "cood_l_to_cood_h": defaultdict(list),
    "cood_h_to_cood_l": defaultdict(list)
}))

start = time.time()
print('Reading group txt')
trans2chr = {}
trans2gene = {}

# 读取divide2group.txt并填充字典
with open(group_txt, 'r') as file:
    for line in file:
        columns = line.strip().split('\t')
        chr_id = columns[0]
        gene_id = columns[1]
        introns_i_sp = columns[2]
        introns_sp = columns[3]

        # 将 trans_list 从字符串转换为列表
        trans_list = ast.literal_eval(columns[4])

        # 填充group_dict，按chr_id、introns_i_sp和introns_sp进行嵌套索引
        group_dict[chr_id][introns_i_sp]["introns_sp_to_info"][introns_sp] = {
            "gene_id": gene_id,
            "trans_list": trans_list,
            # "junction_low": junction_low,
            # "junction_high": junction_high,
            "junction_read": 0,
            "read_assign": 0
        }

        # 将内含子的坐标添加到cood_l_to_cood_h和cood_h_to_cood_l列表中
        intron_low, intron_high = map(int, introns_sp.split('-'))
        group_dict[chr_id][introns_i_sp]["cood_l_to_cood_h"][intron_low].append(intron_high)
        group_dict[chr_id][introns_i_sp]["cood_h_to_cood_l"][intron_high].append(intron_low)
        for trans_id in trans_list:
            if trans_id not in trans2chr.keys():
                trans2chr[trans_id] = chr_id
            if trans_id not in trans2gene.keys():
                trans2gene[trans_id] = gene_id

# # 示例调用，打印字典内容
# pretty_print_dict(group_dict)
end = time.time()
# print(f"Reading divide2group.txt completed in {end - start:.2f} seconds.")

'''扫描bam文件，找各个分组的junction read'''
start = time.time()
print('Scanning bam file')


# 根据cigar字符串获取read比对数据
# 现在只取跳过区域即可
def real_match(cigar: str, cood_low: int):
    # 返回一个包括一个或多个跳过区域的list
    region_list = []
    # 比对区域的起始坐标
    start = cood_low
    end = cood_low
    tmp = ''
    # 不能找到一个N就撤，要找到最后，所以标志位的作用要修改成将当前region存入返回值
    for c in cigar:
        if c.isdigit():
            tmp += c
        else:
            l = int(tmp)
            # 软跳过，一般出现在头尾，直接修改上一个区间的末尾？
            if c == 'S':
                # 更新下一个区域的跳过位置
                start += l
            # 匹配
            if c == 'M':
                # 注意考虑边界！
                end = start + l - 1
                start = end + 1
            # 可变剪切区域发现
            if c == 'N':
                # 获取跳过区域
                end = start + l - 1
                region_list.append((start, end))
                start = end + 1
            # 根据不同字符完成操作后，要把tmp清零
            tmp = ''
        # 取现在的
        # 读bam文件
    if region_list:
        return region_list
    else:
        return 0


# 建立辅助字典，来加快匹配
helper_dict = build_helper_dict(group_dict)
# 读bam文件

bf = pysam.AlignmentFile(bam_name, "rb")

i = 0
# print('circle begin')
for read in bf:
    if not read:
        break
    cigar = read.cigarstring
    if 'N' not in cigar:
        continue
    block = read.get_blocks()[0]  # 获取read的起始坐标
    # pysam中的染色体id
    tid = int(str(read).split()[2].split('#')[1])
    # 得到对应的染色体名称（为字符串）
    chr_id = str(bf.get_reference_name(tid))
    region_list = real_match(cigar, block[0])
    # 就从这开始，根据读到的region去找落在哪个分组的junction上了
    update_junction_read(group_dict, region_list, helper_dict, chr_id)

end = time.time()
print(f"Scanning BAM file completed in {end - start:.2f} seconds.")
print(f"updated_count:{updated}")

start = time.time()
print('Allocating reads to groups')
'''内含子区域read数分配到组'''
# 对于rc结果中的每一个独立内含子，在gj表中搜索与它相关的分组，按照分组的jr数分配其read计数
# 然后再针对每一个分组，将read分配到异构体
# 获取各个独立内含子区域的read数
iread_dict = {}
print('Reading intronic reads count file')
with open(iread_output, 'r') as ic:
    ic.readline()
    lines = ic.readlines()
    for line in lines:
        data = line.split()
        old_id = data[0]
        id2list = old_id.split('-')
        new_id = id2list[0] + '-' + id2list[1] + '-' + id2list[2]
        # if int(data[1]):
        iread_dict[new_id] = int(data[1])
print('allocate_reads_to_groups')


def allocate_reads_to_groups(iread_dict, group_dict):
    for introns_i_sp_key, total_reads in iread_dict.items():
        # 提取 chr_id 和 introns_i_sp
        chr_id, introns_i = introns_i_sp_key.split('-')[0], introns_i_sp_key.split('-')[1:]
        introns_i_sp = '-'.join(introns_i)

        # 获取该独立内含子对应的分组
        groups = group_dict.get(chr_id, {}).get(introns_i_sp, {}).get("introns_sp_to_info", {})

        # 检查 groups 是否有效
        if not groups:
            # print(f"No groups found for {introns_i_sp} in {chr_id}.")
            continue

        # 计算总的 junction_read
        total_junction_read = sum(group_info["junction_read"] for group_info in groups.values())

        # 按比例分配读数
        if total_junction_read > 0:
            # print(f"Distributing reads for introns_i_sp: {introns_i_sp}")
            for introns_sp, group_info in groups.items():
                junction_read = group_info["junction_read"]
                if junction_read > 0:
                    proportion = junction_read / total_junction_read
                    allocated_reads = proportion * total_reads
                    # 更新对应分组的 read_assign
                    group_info["read_assign"] += allocated_reads
                # else:
                #     print(f"Group {introns_sp} has zero junction_read, skipping allocation.")


# 调用函数分配读数
allocate_reads_to_groups(iread_dict, group_dict)
end = time.time()
print(f"Allocating reads to groups completed in {end - start:.2f} seconds.")

start = time.time()
print('allocate_reads_to_transcripts')


def read_transcript_expression(expression_file):
    """读取转录本表达水平文件，返回转录本及其对应的表达水平字典。"""
    expression_data = pd.read_csv(expression_file, sep='\t', usecols=["Name", "TPM"])
    return {row['Name']: row['TPM'] for _, row in expression_data.iterrows()}


def allocate_reads_to_transcripts(group_dict, expression_dict):
    final_output = {}  # 最终输出结果

    for chr_id, intron_groups in group_dict.items():
        for introns_i_sp, groups in intron_groups.items():
            for introns_sp, group_info in groups["introns_sp_to_info"].items():
                read_assign = group_info["read_assign"]
                trans_list = group_info["trans_list"]

                # 确保所有独立内含子信息都初始化，即使没有读取数
                if chr_id not in final_output:
                    final_output[chr_id] = {}
                if introns_i_sp not in final_output[chr_id]:
                    final_output[chr_id][introns_i_sp] = {}
                if introns_sp not in final_output[chr_id][introns_i_sp]:
                    final_output[chr_id][introns_i_sp][introns_sp] = {}

                for trans_id in trans_list:
                    # 初始化每个转录本的结构
                    if trans_id not in final_output[chr_id][introns_i_sp][introns_sp]:
                        final_output[chr_id][introns_i_sp][introns_sp][trans_id] = {
                            "read_count": 0,
                            "intron_sp": introns_sp  # 保留intron_sp
                        }

                # 计算表达值并分配读取数
                total_expression = sum(expression_dict.get(trans_id, 0) for trans_id in trans_list)
                if total_expression > 0:
                    for trans_id in trans_list:
                        proportion = expression_dict.get(trans_id, 0) / total_expression
                        allocated_reads = proportion * read_assign
                        final_output[chr_id][introns_i_sp][introns_sp][trans_id]["read_count"] += allocated_reads

    return final_output


# 读取转录本表达水平
print("Reading expression file")

expression_dict = read_transcript_expression(expression_file)

# 调用函数进行分配并获得最终输出
final_read_distribution = allocate_reads_to_transcripts(group_dict, expression_dict)
end = time.time()
print(f"Allocating reads to transcripts completed in {end - start:.2f} seconds.")

# print(f"Allocating reads to transcripts completed in {end - start:.2f} seconds.")

start = time.time()
print('save_final_read_distribution')


def save_final_read_distribution(final_read_distribution, output_file):
    rows = []
    # 遍历新的分层结构，构建行数据
    for chr_id, intron_groups in final_read_distribution.items():
        for introns_i_sp, introns_data in intron_groups.items():
            for introns_sp, trans_data in introns_data.items():
                for trans_id, data in trans_data.items():
                    # 构建独立内含子坐标格式：chr-gene_id-introns_i_sp
                    independent_intron = f"{chr_id}-{trans2gene[trans_id]}-{introns_i_sp}"
                    rows.append({
                        "independent_intron": independent_intron,
                        "intron_in_isoform": introns_sp,
                        "isoform_id": trans_id,
                        "allocated_reads": round(data["read_count"], 4)  # 保留四位小数
                    })
    # 转换为 DataFrame
    df = pd.DataFrame(rows)

    # 按独立内含子坐标、内含子坐标、转录本ID排序
    # df = df.sort_values(by=["chr", "independent_intron", "intron_sp", "transcript_id"])

    # 将 DataFrame 导出为 TXT 文件，使用制表符作为分隔符
    df.to_csv(output_file, sep='\t', index=False)


# 调用保存结果的函数
output_file = output_folder + pure_file_name + '.txt'

save_final_read_distribution(final_read_distribution, output_file)
end = time.time()
print(f"Saving final read distribution completed in {end - start:.2f} seconds.")

time = datetime.datetime.now()
print(time)
print(time - time_s)
