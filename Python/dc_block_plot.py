#!/usr/bin/env python
# coding: utf-8

# In[ ]:


import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns


# In[ ]:


df = pd.read_csv('./__dc_block__.csv')
df.head()


# In[ ]:


a_anodic = df[
    (df['diameter'] > 1)
    & (df['guess'] > 0)
]
c_anodic = df[
    (df['diameter'] < 1)
    & (df['guess'] > 0)
]
a_cathodic = df[
    (df['diameter'] > 1)
    & (df['guess'] < 0)
]
c_cathoodic = df[
    (df['diameter'] < 1)
    & (df['guess'] < 0)
]


# In[ ]:


a_anodic_clean = a_anodic[a_anodic['guess'] != 40].pivot(columns=['diameter'], index='dz', values='guess')


# In[ ]:


f, ax = plt.subplots(figsize=(9, 6))
sns.heatmap(a_anodic_clean)
plt.show()