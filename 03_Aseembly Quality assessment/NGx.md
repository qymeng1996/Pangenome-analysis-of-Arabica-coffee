# NGx

```sh
module load arm/seqkit/2.8.2

for i in /share/home/qymeng24/Coffee/Genome/DeNove/00_Ref/*Chr.fa;

do

index=$(basename $i | sed 's/.Chr.fa//')

python break_into_contigs.py $i $index.Contig.fa


seqkit stats -N 10,20,30,40,50,60,70,80,90,100 $index.Contig.fa > $index.stat


done 

```

## Script

```python
# cat break_into_contigs.py 
import sys
import re
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

def break_to_contigs(input_fasta, output_fasta, min_length=100):
    """
    将基因组序列按 N 碱基切断，并过滤掉太短的 contigs。
    """
    contig_records = []
    
    # 遍历输入的染色体文件
    for record in SeqIO.parse(input_fasta, "fasta"):
        # 使用正则表达式按一个或多个 N/n 进行分割
        # 结果会返回所有非 N 的碱基字符串
        scaffold_seq = str(record.seq)
        raw_contigs = re.split(r'[Nn]+', scaffold_seq)
        
        counter = 1
        for seq_str in raw_contigs:
            if len(seq_str) >= min_length:
                # 构造新的 Contig ID，例如: Chr01_p1
                new_id = f"{record.id}_p{counter}"
                new_record = SeqRecord(
                    Seq(seq_str),
                    id=new_id,
                    description=f"source:{record.id} length:{len(seq_str)}"
                )
                contig_records.append(new_record)
                counter += 1
                
    # 将结果写入文件
    if contig_records:
        SeqIO.write(contig_records, output_fasta, "fasta")
        print(f"处理完成！生成了 {len(contig_records)} 个 Contigs。")
    else:
        print("未发现有效序列，请检查输入文件。")

if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("用法: python break_into_contigs.py <input.fasta> <output.fasta> [min_length]")
    else:
        in_file = sys.argv[1]
        out_file = sys.argv[2]
        min_len = int(sys.argv[3]) if len(sys.argv) > 3 else 100
        break_to_contigs(in_file, out_file, min_len)
```

