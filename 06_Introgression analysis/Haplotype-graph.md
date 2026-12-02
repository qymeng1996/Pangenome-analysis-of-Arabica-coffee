# Construct the haplotype graph

```
cat ~/Coffee/Genome/DeNove/00_Ref/ET39.Chr.fa.fai | cut -f 1,2 > Length 

bedtools makewindows -g Length -w 100000 > Windows.bed  

cat  Windows.bed | grep Chr1c | awk '{print $0"\t"NR}' | while read id; do arr=($id);  echo " vcftools --vcf Chromosome/Chr1c.vcf --chr ${arr[0]} --from-bp ${arr[1]} --to-bp ${arr[2]} --recode --recode-INFO-all --stdout > 100k_Windows/${arr[0]}_${arr[3]}_${arr[1]}_${arr[2]}.vcf"; done  | xargs -I {} echo "dsub -n VCF -R 'cpu=1' -o %J.out -q arm -aa \"{}\""  | bash


ls *vcf | sed 's/.vcf//' | while read id; do cat $id.vcf   | grep -v "^##" | cut -f 3,10- | sed 's#0/0#0#g' | sed 's#1/1#1#g' > ../../100k_Matrix/Chr1e/$id.txt ; done 

python  hierarchical_clustering.py  -i Chr1c_1_0_100000.txt -o Chr1c_1_0_100000 -k 48 -d jaccard  --no-plot 
```

## Scripts

```
# cat hierarchical_clustering.py 
import argparse
import pandas as pd
import numpy as np
from scipy.cluster.hierarchy import dendrogram, linkage, fcluster
from scipy.spatial.distance import pdist, squareform
import matplotlib.pyplot as plt
import warnings
import os
warnings.filterwarnings('ignore')

def hierarchical_clustering(data_file, output_file, max_clusters=10, method='ward', metric='euclidean', 
                          fig_width=12, fig_height=8, plot_dendrogram=True):
    """
    执行层次聚类分析
    
    参数:
    data_file: 输入数据文件路径
    output_file: 输出结果文件路径
    max_clusters: 最大聚类数 (<=10)
    method: 连接方法 ('ward', 'single', 'complete', 'average', 'weighted', 'centroid', 'median')
    metric: 距离度量 ('euclidean', 'hamming', 'jaccard', 'matching'等)
    """
    
    # 1. 读取数据
    print(f"正在读取数据: {data_file}")
    data = pd.read_csv(data_file, sep='\t')
    
    # 检查数据格式
    if 'ID' not in data.columns:
        print("错误: 数据文件中应包含'ID'列作为行标识")
        return None, None, None
    
    # 设置索引为ID
    data = data.set_index('ID')
    
    # 2. 数据转置：对样本（列）进行聚类
    # 原始数据中，每个样本是一列，我们需要对样本进行聚类
    samples = data.columns.tolist()
    sample_data = data.T  # 转置，使样本成为行
    
    print(f"数据形状: {data.shape}")
    print(f"样本数量: {len(samples)}")
    print(f"特征数量: {data.shape[0]}")
    
    # 3. 计算距离矩阵
    print(f"使用'{metric}'距离计算样本间的距离矩阵...")
    
    # 对于0-1数据，选择合适的距离度量
    if metric == 'jaccard':
        # 对于二元数据，Jaccard距离可能更合适
        distance_vector = pdist(sample_data, metric=metric)
    else:
        # 计算距离向量
        distance_vector = pdist(sample_data, metric=metric)
    
    # 转换为方阵格式（用于轮廓系数计算）
    distance_matrix = squareform(distance_vector)
    
    # 4. 层次聚类
    print(f"使用'{method}'方法进行层次聚类...")
    Z = linkage(distance_vector, method=method)
    
    # 5. 确定最佳聚类数
    print("确定最佳聚类数...")
    
    # 使用轮廓系数确定最佳聚类数
    from sklearn.metrics import silhouette_score
    
    best_k = 2
    best_score = -1
    
    for k in range(2, max_clusters + 1):
        clusters = fcluster(Z, k, criterion='maxclust')
        if len(set(clusters)) > 1:  # 确保有多个聚类
            # 确保距离矩阵对角线为0
            distance_matrix_fixed = distance_matrix.copy()
            np.fill_diagonal(distance_matrix_fixed, 0)
            
            # 计算轮廓系数
            score = silhouette_score(distance_matrix_fixed, clusters, metric='precomputed')
            if score > best_score:
                best_score = score
                best_k = k
    
    print(f"最佳聚类数: {best_k} (轮廓系数: {best_score:.4f})")
    
    # 6. 获取最佳聚类结果
    print("生成聚类结果...")
    clusters = fcluster(Z, best_k, criterion='maxclust')
    
    # 7. 创建主输出结果（两行格式）
    print(f"保存聚类结果到: {output_file}")
    
    with open(output_file, 'w') as f:
        # 写入样本行
        f.write("Sample\t" + "\t".join(samples) + "\n")
        # 写入聚类行
        f.write("Cluster\t" + "\t".join(str(cluster) for cluster in clusters) + "\n")
    
    # 8. 生成其他输出文件名
    base_name = os.path.splitext(output_file)[0]
    
    # 保存详细结果
    detail_file = f"{base_name}_detail.txt"
    detail_df = pd.DataFrame({
        'Sample': samples,
        'Cluster': clusters
    })
    detail_df.to_csv(detail_file, sep='\t', index=False)
    print(f"详细结果已保存: {detail_file}")
    
    # 9. 生成聚类统计信息
    stats_file = f"{base_name}_stats.txt"
    with open(stats_file, 'w') as f:
        f.write("="*60 + "\n")
        f.write("层次聚类分析统计\n")
        f.write("="*60 + "\n")
        f.write(f"输入文件: {data_file}\n")
        f.write(f"输出文件: {output_file}\n")
        f.write(f"样本数: {len(samples)}\n")
        f.write(f"特征数: {data.shape[0]}\n")
        f.write(f"最佳聚类数: {best_k}\n")
        f.write(f"轮廓系数: {best_score:.4f}\n")
        f.write(f"距离度量: {metric}\n")
        f.write(f"连接方法: {method}\n")
        f.write("\n聚类统计:\n")
        
        from collections import Counter
        cluster_counts = Counter(clusters)
        for cluster_id in sorted(cluster_counts.keys()):
            count = cluster_counts[cluster_id]
            cluster_samples = [samples[i] for i, c in enumerate(clusters) if c == cluster_id]
            f.write(f"\n簇 {cluster_id}: {count} 个样本\n")
            f.write("  样本: " + ", ".join(cluster_samples) + "\n")
    
    print(f"统计信息已保存: {stats_file}")
    
    # 10. 可视化
    if plot_dendrogram:
        print("生成树状图...")
        
        # 设置图形大小
        plt.figure(figsize=(fig_width, fig_height))
        
        # 绘制树状图
        dendrogram(Z, 
                  labels=samples,
                  orientation='top',
                  distance_sort='descending',
                  show_leaf_counts=True,
                  leaf_rotation=45,
                  leaf_font_size=10)
        
        plt.title(f'Hierarchical Clustering Dendrogram\n(Method: {method}, Distance: {metric}, Best k={best_k})', 
                 fontsize=14, fontweight='bold')
        plt.xlabel('Samples', fontsize=12)
        plt.ylabel('Distance', fontsize=12)
        
        # 在最佳K处添加切割线
        if best_k > 1:
            # 计算切割高度
            heights = sorted(Z[:, 2], reverse=True)
            if len(heights) >= best_k - 1:
                cut_height = heights[best_k - 2]
                plt.axhline(y=cut_height, c='red', linestyle='--', 
                           label=f'Cut at k={best_k}')
        
        plt.legend()
        plt.tight_layout()
        
        # 保存树状图
        dendrogram_file = f"{base_name}_dendrogram.png"
        plt.savefig(dendrogram_file, dpi=300, bbox_inches='tight')
        print(f"树状图已保存: {dendrogram_file}")
        plt.show()
        
        # 绘制轮廓系数图
        plt.figure(figsize=(8, 6))
        
        # 计算所有k值的轮廓系数
        silhouette_scores = []
        for k in range(2, max_clusters + 1):
            clusters_k = fcluster(Z, k, criterion='maxclust')
            if len(set(clusters_k)) > 1:
                distance_matrix_fixed = distance_matrix.copy()
                np.fill_diagonal(distance_matrix_fixed, 0)
                score = silhouette_score(distance_matrix_fixed, clusters_k, metric='precomputed')
                silhouette_scores.append(score)
            else:
                silhouette_scores.append(0)
        
        plt.plot(range(2, max_clusters + 1), silhouette_scores, 'bo-', linewidth=2, markersize=8)
        plt.axvline(x=best_k, color='red', linestyle='--', alpha=0.7)
        plt.xlabel('Number of Clusters (k)', fontsize=12)
        plt.ylabel('Silhouette Score', fontsize=12)
        plt.title(f'Silhouette Analysis for Optimal k\nBest k = {best_k} (Score={best_score:.3f})', fontsize=14)
        plt.grid(True, alpha=0.3)
        plt.tight_layout()
        
        silhouette_file = f"{base_name}_silhouette.png"
        plt.savefig(silhouette_file, dpi=300, bbox_inches='tight')
        print(f"轮廓系数图已保存: {silhouette_file}")
        plt.show()
    
    print(f"\n主输出文件已保存: {output_file}")
    print("输出格式:")
    print("  第一行: 样本名称 (tab分隔)")
    print("  第二行: 对应聚类编号 (tab分隔)")
    
    return samples, clusters, best_k

def main():
    # 设置命令行参数
    parser = argparse.ArgumentParser(description='层次聚类分析脚本')
    parser.add_argument('-i', '--input', required=True, help='输入数据文件路径 (txt/csv格式)')
    parser.add_argument('-o', '--output', required=True, help='输出结果文件路径')
    parser.add_argument('-k', '--max_clusters', type=int, default=10, 
                       help='最大聚类数 (默认: 10)')
    parser.add_argument('-m', '--method', default='ward', 
                       choices=['ward', 'single', 'complete', 'average', 'weighted', 'centroid', 'median'],
                       help='层次聚类连接方法 (默认: ward)')
    parser.add_argument('-d', '--distance', default='euclidean',
                       choices=['euclidean', 'hamming', 'jaccard', 'braycurtis', 'cityblock', 
                               'cosine', 'dice', 'kulsinski', 'matching', 'rogerstanimoto', 
                               'russellrao', 'sokalmichener', 'sokalsneath', 'yule'],
                       help='距离度量方法 (默认: euclidean)')
    parser.add_argument('--no-plot', action='store_true', 
                       help='不生成可视化图形')
    
    args = parser.parse_args()
    
    # 执行层次聚类
    try:
        samples, clusters, best_k = hierarchical_clustering(
            data_file=args.input,
            output_file=args.output,
            max_clusters=args.max_clusters,
            method=args.method,
            metric=args.distance,
            plot_dendrogram=not args.no_plot
        )
        
        if samples is not None and clusters is not None:
            # 打印简化的输出
            print("\n" + "="*60)
            print("聚类分析完成!")
            print("="*60)
            print(f"最佳聚类数: {best_k}")
            print(f"主输出文件: {args.output}")
            
            # 在终端显示两行格式
            print(f"\n主输出文件内容预览:")
            print("Sample\t" + "\t".join(samples[:5]) + "\t...")  # 显示前5个样本
            print("Cluster\t" + "\t".join(str(c) for c in clusters[:5]) + "\t...")
            
            print(f"\n完整结果已写入文件: {args.output}")
            
    except Exception as e:
        print(f"错误: {str(e)}")
        import traceback
        traceback.print_exc()

if __name__ == "__main__":
    main()
```

