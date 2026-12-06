import os
import argparse


# 判断内含子是否属于该独立内含子
def judge_individual_intron(i_coord: str, o_coord: str) -> bool:
    ic = i_coord.split()
    oc = o_coord.split()
    return int(ic[0]) <= int(oc[0]) and int(ic[1]) >= int(oc[1])


# 读取独立内含子区域的数据 (gtf -d 输出)
def read_introns_d(introns_d_file: str):
    all_gene_dict_d = {}
    with open(introns_d_file) as ib:
        for line in ib.readlines():
            il = line.split()
            gene_id = il[3]
            if gene_id in all_gene_dict_d:
                index = len(all_gene_dict_d[gene_id])
                all_gene_dict_d[gene_id].append([index, il[1], il[2], il[0]])
            else:
                all_gene_dict_d[gene_id] = [[0, il[1], il[2], il[0]]]
    return all_gene_dict_d


# 读取转录本内含子的数据 (gtf -i 输出)
def read_introns_i(introns_i_file: str):
    all_gene_dict_i = {}
    with open(introns_i_file) as ib:
        for line in ib.readlines():
            il = line.split()
            gene_id = il[5]
            trans_id = il[4]
            intron_coord = str(il[1]) + ' ' + str(il[2])
            if gene_id not in all_gene_dict_i:
                all_gene_dict_i[gene_id] = {trans_id: [intron_coord]}
            else:
                if trans_id in all_gene_dict_i[gene_id]:
                    all_gene_dict_i[gene_id][trans_id].append(intron_coord)
                else:
                    all_gene_dict_i[gene_id][trans_id] = [intron_coord]
    return all_gene_dict_i


# 分组操作
def divide_into_groups(g_dict: dict, all_gene_dict_d: dict, g_id: str, all_group_dict: dict):
    group_gene_dict = {}
    try:
        introns_count = len(all_gene_dict_d[g_id])
    except KeyError:
        return all_group_dict  # 如果找不到基因id，直接返回

    for introns in all_gene_dict_d[g_id]:
        origin_coordinate = str(introns[1]) + ' ' + str(introns[2])
        group_gene_dict[origin_coordinate] = {}
        for trans in g_dict.keys():
            for intron_coordinate in g_dict[trans]:
                if judge_individual_intron(intron_coordinate, origin_coordinate):
                    if intron_coordinate not in group_gene_dict[origin_coordinate]:
                        group_gene_dict[origin_coordinate][intron_coordinate] = [str(trans)]
                    else:
                        group_gene_dict[origin_coordinate][intron_coordinate].append(trans)
                    break
        if not group_gene_dict[origin_coordinate]:
            del group_gene_dict[origin_coordinate]

    if group_gene_dict:
        all_group_dict[g_id] = group_gene_dict
    return all_group_dict


# 写入分组结果到文件
def write_group_results(all_group_dict: dict, all_gene_dict_d: dict, output_file: str):
    with open(output_file, 'w') as dt:
        for gene_id in all_group_dict:
            chr_id = str(all_gene_dict_d[gene_id][0][3])
            for introns_i in all_group_dict[gene_id]:
                for introns in all_group_dict[gene_id][introns_i]:
                    introns_i_sp = introns_i.replace(' ', '-')
                    introns_sp = introns.replace(' ', '-')
                    trans_l = str(all_group_dict[gene_id][introns_i][introns]).split()
                    trans_list = " ".join(trans_l)
                    write_str = f"{chr_id}\t{gene_id}\t{introns_i_sp}\t{introns_sp}\t{trans_list}\n"
                    dt.write(write_str)
    print(f"Finished writing results to {output_file}")


# 主函数，处理命令行输入，调用各个功能函数
def main():
    parser = argparse.ArgumentParser(description="Divide introns into groups based on gtf -d and gtf -i files.")
    parser.add_argument('gtf_file', help="Path to the gtf file (input).")
    parser.add_argument('introns_d_file', help="Path to the introns_d.bed file (gtf -d output).")
    parser.add_argument('introns_i_file', help="Path to the introns_i.bed file (gtf -i output).")
    parser.add_argument('-o', '--output_folder', default='./', help="Output folder (default is './').")
    parser.add_argument('--output_file', default='./divide2group.txt', help="Output file (default is './divide2group.txt').")
    args = parser.parse_args()

    # 读取 gtf -d 和 gtf -i 的输出
    all_gene_dict_d = read_introns_d(args.introns_d_file)
    all_gene_dict_i = read_introns_i(args.introns_i_file)

    # 分组操作
    all_group_dict = {}
    for gene_id in all_gene_dict_i:
        all_group_dict = divide_into_groups(all_gene_dict_i[gene_id], all_gene_dict_d, gene_id, all_group_dict)

    # 输出结果到文件
    write_group_results(all_group_dict, all_gene_dict_d, args.output_file)


if __name__ == '__main__':
    main()
