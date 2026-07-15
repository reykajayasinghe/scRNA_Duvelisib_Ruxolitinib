
rspecific=Seurat_v3_analysis_auto_v0.6.R
for sample in MGI1059_TWJG-PA073_1-Ch57_IDC MGI1059_TWJG-PA073_2-Ch57_CART19-IDC-cont MGI1059_TWJG-PA073_3-Ch57_CART19-IDC-Duv MGI1059_TWJG-PA073_4-Ch57_CART19-Ramos-Duv MGI1059_TWJG-PA073_5-Ch57_CART19-Ramos-IDC-Cont MGI1059_TWJG-PA073_6-Ch57_CART19-Ramos-IDC-Duv MGI1059_TWJG-PA073_7-Ch57_CART19-Ramos-IDC-Rux; do
	outputnohup=${sample}.out
	nohup Rscript ${rspecific} \
       	 -i /diskmnt/primary/Dipersio/htcf.wustl.edu/files/DdaoV8Xj/Dipersio_MGI1059_10X/${sample}/outs/raw_feature_bc_matrix \
       	 -s ${sample} \
       	 -o ${sample} > ${outputnohup} 2>&1&
done
