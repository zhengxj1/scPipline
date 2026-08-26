conda create -n cpdb -c conda-forge python=3.8 pip -y
conda activate cpdb
pip install cellphonedb -i https://pypi.tuna.tsinghua.edu.cn/simple --default-timeout=600

 /home/jing/Desktop/biopipline/cellphoneDB/
curl https://raw.githubusercontent.com/Teichlab/cellphonedb/master/in/example_data/test_counts.txt --output test_counts.txt
curl https://raw.githubusercontent.com/Teichlab/cellphonedb/master/in/example_data/test_meta.txt --output test_meta.txt
cellphonedb method statistical_analysis test_meta.txt test_counts.txt
cellphonedb method analysis test_meta.txt test_counts.txt 
cellphonedb method analysis test_meta.txt test_counts.h5ad

python

import cellphonedb


