# Network-Medicine-Alzheimer-s-dataset-
# Network-Medicine-Alzheimer-s-dataset-

# AD: Alzheimer's Disease
- A progressive neurodegenerative disorder and the most common cause of dementia
- Primarily affects older adults, leading to memory loss and cognitive decline
- Characterized by amyloid-β plaques and neurofibrillary tangles in the brain
- Results in neuronal damage, brain atrophy, and impaired daily functioning
- It is Impaired protein clearance and lysosomal dysfunction
- Chronic neuroinflammation and cytokine signaling
- Disrupted vesicle trafficking and synaptic remodeling
- Cytoskeletal instability and programmed cell death
  
# Exploratory Data analysis()
At the end of the module 1 
We will obtain the differentially expressed genes
Which is 4615
Dimension is **4615 x 522**

## Importing data 
- Dataset - AD: Alzheimer's Disease
- Disease is from GEO public repository
- input_parameter$path  [1] "project/GEO/dataset/AD"
- names(input_file) #it is our input data consists of the matrix and two lists
  "data" "control" "case" 
-  dim(input_file$data) #the transcriptomic matric is of 19460 genes and 522              samples  
 [1] 19460 522  #matrix.txt
-  length(input_file$control)   
 [1] 238  #CTL.txt
-  length(input_file$case)   
 [1] 284  #AD.txt

## Pre-processing phase
<img width="865" height="477" alt="image" src="https://github.com/user-attachments/assets/ae6732c4-4e22-4fd7-bf62-9122b8dc03cc" />

t.test is equal to the false because the size of the samples are not same
Control sample is 238 and case sample is 284

**- Interquartile range (IQR) frequency distribution**
We remove the gene with the small interquartile range < 0.11 and the number of the zero values greater than the chosen threshold which is 75 percent ● We remove the gene less than 0.11 because they have the same distribution in both the samples and of no use, we see gray bar which is the RNA discarded ● We do paired t test on each gene in a row to get the p value and then we do false discovery rate for the correction of the multiple p values it is recommended to perform IQR first it will narrow down our list by removing the gene with small inter quartile range and after narrowing down we can assign the list to fdr which will make less computation work to do
● All the genes in the grey bar discarded only the red colour are retained

**- Scatter plot of the non zeros value**
he IQR check the data around the median it only filter the 50 percent of data so for more filter we will select the percentage of zero allowed we will remove the genes with less than 25 percent of the nonzero value and more than 75 percent of the zero value in the samples ● Below all the grey dot RNA are discarded ● Vertical and horizontal line are the chosen threshold on x axis it is IQR with threshold 0.11 and on y axis it is percentage of the non zero value which is 25 percent

<img width="642" height="163" alt="image" src="https://github.com/user-attachments/assets/52551661-56a2-4178-ac93-b56d78c354fc" />

## Filtering phase
<img width="857" height="427" alt="image" src="https://github.com/user-attachments/assets/f94a571c-ec03-4676-b707-d58fb1362238" />
 
**-Fold_change(FC) frequency distribution**
the log2FC is zero means the expression of the gene in both case and control sample is same we keep the FC 1 which log is log2FC = 0 it means we are taking all the expression profile same, high and low 
The zero means the expression is same in both the samples and we can see we have genes highly with the same expression
Most of the genes have zero log2 FC value 
Means the FC is 1 no change in the expression
We keep the IQR = 0.11 and treshhold FC equal to 1

**- volcano plot**
- Vertical and horizontal line represent the threshold 
- Our vertical line which is log 2 FC is zero so it is in the middle 
- Our horizontal threshold line is 0.05 p adjusted value in -log10
  
This **volcano plot** shows which RNA genes are significantly upregulated or downregulated between two conditions, based on both fold-change and statistical significance.
**- X-axis (Log2 Fold-change):**  
Measures how much gene expression changes.
- Left side = downregulated genes (lower expression). Less than zero
- Right side = upregulated genes (higher expression). More than zero
- Centered around 0 = no change.
  
**- Y-axis (-Log10 adjusted p-value):**
Measures statistical significance.
- Higher values = more significant changes.  
Genes at the top are most confidently differentially expressed.
- Yellow dots ("up"):  
Genes significantly upregulated — high fold-change and low p-value.
- Blue dots ("down"):  
Genes significantly downregulated — low fold-change and low p-value.
- Gray dots ("delete"):  
Genes not significantly different — either low fold-change or high p-value.
These are filtered out and not considered biologically meaningful.

**- Heatmap of differently expressed RNAs**
this is Hierarchical clustering
It is expression level of genes across the samples
- Row represent the differently expressed RNAs in the matrix
- Column represent the samples
  
Group of genes which are upregulated in the case sample are turned off in the control sample and vice versa
Our focus is case samples the genes that are turned on in case samples are upregulated and are downregulated in the control samples
- Blue are the downregulated genes
- Yellow are the up regulated genes
<img width="879" height="473" alt="image" src="https://github.com/user-attachments/assets/0c907929-0a89-4e98-a6f1-951f149f7da1" />

# Network analysis()
At the end of the module we will obtain the correlation network and the optimal number 
of clusters

## Building correlation network and checking network integrity
- names(network)  
[1] "network"         "num_node"        "num_edge"        "w_adj"           
"threshold_corr" 
[6] "cluster_size"    "idx"             "cluster_score"   "partition_score"
- network$num_node  
[1] 3945
- network$num_edge  
[1] 1232979
- network$threshold_corr  
[1] 0.4902

**- correlation network**
- I am choosing the strict correlation because i already have lots of DEG due to low FC so i am keeping the network of the highly correlated genes my threshold of pearson correlation is **0.93**
- I want to keep the highly correlated network and also keep the integrity of the network to build the  network
- We use pearson correlation between the pair of genes to build the network
- Our threshold of correlation coefficient is **0.4902** 
- All the edges of pair of genes more than this threshold will form the network
- We can see positive and negative correlation of nodes which are the property of swimmer
- This is the distribution of the pair of genes and by setting the right threshold we will get the genes in red
- The red bars are the highly correlated pair of genes and grey are the poorly correlated pair of genes which has weak correlation so we discard them
- The threshold of percentage correlation is 0.8 which is the the 80 percent of the whole network and if it is 0,93 like in my case then it is 93 percent of the whole network

**- Network integrity plot**
- We have one connecting component it depends on the threshold value which is 0.492 which give us the manageable network and avoid more than one components
- 1 means all the nodes fall in to the one component which is the largest connecting component(LCC) and the network is fully connected it is a dense graph
- By increasing the correlation value we might lose the integrity and got the sparse graph
- X axis represents the pearson correlation threshold
- Y axis represents the fraction of nodes populating the largest component
- Dashed red line correspond to the selected threshold

<img width="862" height="352" alt="image" src="https://github.com/user-attachments/assets/af060b3a-ab6a-44f4-8f1e-5980198a3465" />

## Finding communities in the network

- network$cluster_size  
[1]  660 1032 2253
- network$cluster_score  
[1] 88.0 81.6 86.3
- network$partition_score  
[1] 55.8
<img width="877" height="370" alt="image" src="https://github.com/user-attachments/assets/e645fd31-77e0-41a0-9b81-2b683c35c9cc" />

The image shows a Scree Plot used in the Elbow Method for determining the optimal number of clusters in k-means clustering
- X-axis: Number of clusters (k), ranging from 0 to 10.
- Y-axis: Sum of Squared Errors (SSE), which measures how close points are to their cluster centroids.
- Curve: SSE decreases as the number of clusters increases. Elbow Point: Marked at k = 3, where the curve bends sharply. As you increase the number of clusters, SSE decreases because
- clusters become smaller and points are closer to centroids. However, after a certain point, adding more clusters gives diminishing returns.
- The elbow point (here at k = 3) is where the rate of SSE reduction slows down significantly. This is considered the optimal number of clusters.

# Switch Mining()
we will get the swutch genes at the end of this module
## APCC distribution
- The Average pearson correlation coefficient measured how the node are co expressed or co related with the nearest neighbour it can be positive or negative correlation in the correlation network
- APCC value is assigned to each node in the correlation network
- We have three kind of distribution
  
1. Party hub (highly correlated)
2. Date hub(low correlated)
3. Fight club hub (anti correlated negative value of the correlation)
   
- X axis represent the APCC value
- Y axis refers the probability density
<img width="356" height="455" alt="image" src="https://github.com/user-attachments/assets/0d8ea6d2-13b4-40d4-ab8d-da9de55bdf7b" />

<img width="477" height="332" alt="image" src="https://github.com/user-attachments/assets/9d07b267-0c61-4a04-87f0-a030d52564ec" />

## Building the heat cartography map
GA(Guimera amaral) cartography After applying the k mean algorithm we got k clusters which is 3, we will look at the nodes role is each cluster There are three kind of nodes in a cluster or community
1. Peripheral node
2. Module centre (local hub)
3. connectores
   
- Peripheral node interact with the node inside the community mostly they have moderate participation coefficient ,P and moderate within-module degree ,Z and all them fall into the R1 region of the GA cartography
- Moderate centre these are the nodes that always interact inside the community they are called local hubs too they have low participation coefficient ,P value and very high within module degree Z they fall into the region R5 ,R6 and R7
- Connectores these are the nodes that interact inside but also outside of their community, they can interact the other clusters nodes too and effect them they have very high participation coefficient ,P value and very low within module degree Z value and all the node fall into the R4 region
- With the distribution of nodes with in a region of the GA cartography we can say this is a scale free network with few hubs with many links and many nodes with few link
- We colour each node with APCC that is adding the 3rd dimension the red colour is the highly connected nodes to their neighbour has high correlation value they are party hubs and the blue colour are nodes that are anti correlated to there neighbour and are fight club hub
- We see here switch genes are fight club hubs they are highly anti correlated to their neighbours if the switch gene is up regulated the neighbour nodes are down regulated we know that by looking at APCC and they fall in to the R4 region of the GA cartography region means they are the connectors they interact with the clusters and have high P value and very low Z value

<img width="386" height="436" alt="image" src="https://github.com/user-attachments/assets/8dc45b72-0066-4a98-978a-bf6f28ff57af" />

<img width="377" height="331" alt="image" src="https://github.com/user-attachments/assets/2a0b3ffd-5109-466f-9654-9fe4422c093b" />

## Identification of switch genes

<img width="502" height="397" alt="image" src="https://github.com/user-attachments/assets/725c3686-496f-45f6-99d7-fa12c376e1ce" />

One of the properties of the swimmer is to show the heat map This heatmap visualizes the expression levels of selected switch RNAs across different samples, helping you spot patterns that distinguish case and control groups.

- Rows: Individual switch RNA genes.
- Columns: Samples, color-coded at the top:
- Red = case group (e.g., disease or treatment)
- green = control group (e.g., healthy or baseline) Color scale (expression levels)
- Yellow (+6) = high expression
- Blue (−6) = low expression

We can see switch genes are turned on in case samples they are upregulated and in control they are downregulated.

# Cytoscape(Identification of clusters and switch genes)
<img width="867" height="357" alt="image" src="https://github.com/user-attachments/assets/1c5963ff-ed4e-43de-ac2d-34169748fbc4" />
<img width="882" height="325" alt="image" src="https://github.com/user-attachments/assets/06205c77-eb64-4a39-accc-eaa4e0776056" />

# Pathway enrichment analysis
## KEGG Pathway
<img width="660" height="388" alt="image" src="https://github.com/user-attachments/assets/4dd810f2-bfd7-4f0a-824c-0b10e931f50c" />

- Lysosome: Impaired lysosomal degradation 
leads to accumulation of tau and amyloid-β. 
Microglia and astrocytes show dysfunctional 
lysosomal activity, contributing to 
neuroinflammation and neuronal death.
- Endocytosis: Disrupted trafficking of APP 
and synaptic vesicles affects amyloid 
processing and neurotransmission.
- Regulation of Actin Cytoskeleton: 
Cytoskeletal instability impairs synaptic 
plasticity and neuronal structure, driven by 
tau pathology.
- Necroptosis: A form of programmed cell 
death linked to neurodegeneration and 
inflammation in AD.
- Infection-related pathways (Salmonella, 
Shigellosis, etc.): Reflect shared immune 
genes (e.g., TLRs, cytokines) rather than 
literal infection, highlighting chronic 
inflammation

## Reactome Pathways
<img width="665" height="338" alt="image" src="https://github.com/user-attachments/assets/15a3a436-6a10-4bf0-bf13-7a4b8ff5658d" />

- Neutrophil Degranulation: Peripheral 
immune cells infiltrate the brain and release 
inflammatory mediators, exacerbating 
neuroinflammation.
- Innate Immune System & Cytokine 
Signaling: Microglia and astrocytes activate 
NF-κB and cytokine cascades, sustaining 
chronic inflammation.
- Membrane Trafficking & Vesicle-Mediated 
Transport: Disruption in vesicle fusion and 
transport effects APP processing and 
lysosomal delivery.
- RIP-mediated NF-κB Activation via ZBP1: 
Specific inflammatory signaling pathway 
linked to necroptosis and immune gene 
expression.
- RHO GTPase Cycle: Regulates actin 
remodeling and synaptic dynamics, impaired 
in AD due to tau-induced cytoskeletal 
damage.

# Run DIAMOnD 
- names (input)  
 [1] "conversion_table"  "interactome"  "seed_proteins"  "disease" 
- dim(input$interactome)   
[1] 138427    5
- names(network)   #we filter our interactome from 138427 to 13397 by forming adjacency matrix
[1] "adj" "nodi"
- dim(network$adj) 
[1] 13397 13397 
- length(network$nodi)   
[1] 13397
- N_iter   
  500

  
DIAMOnD (DIseAse Module Detection) is a network‑medicine algorithm that expands a known set of disease genes by identifying new genes that are unusually connected to them in the human interactome. It is now used to predict novel disease‑associated genes from protein–protein interaction (PPI) networks. DIAMOnD is a computational method designed to uncover disease modules—clusters of genes in the interactome that collectively contribute to a disease. Instead of looking at genes individually, it focuses on how they are connected. A disease module is based on the idea that disease‑related genes tend to cluster together in the interactome . DIAMOnD starts with a set of known disease genes (the “seed protein”) and then:
- Analyzes connectivity patterns between seed protein and all other nodes in the interactome
- Ranks candidate protein by how unexpectedly connected they are to the seed set
- Adds genes iteratively, one at a time, based on statistical significance
- Builds a disease module that expands the original seed list This approach is grounded in the observation that disease genes are not randomly scattered but form dense, statistically enriched neighborhoods

DIAMOnD is powerful because it:
- Predicts new disease genes even when experimental data is limited
- Uses the structure of the interactome rather than expression levels alone
- Supports multi‑omics integration (e.g., with SWIM, WGCNA, GWAS, etc.)
- Improves biomarker discovery by identifying genes functionally close to known disease drivers
- Helps build mechanistic disease networks for cancer, neurodegeneration, and complex diseases

## DIAMOnD algorithm
Diamond uses the **hypergeometric test** to calculate the probability of 
having Ks which is do the k nearest neighbour of a certain protein 
include a significance fraction of seed protein When the p value is small 
we concluded that the list of the nearest neighbour of a certain protein is 
enriched in seed protein respect to what one would expect by chance 
Then we use the **connectivity significance** which is at least one link to 
the seed protein to calculate the smallest p value among all significance 
fraction of interaction and add it to the set of our initial seed protein in 
each iteration, the protein with the highest rank that is lowest 
connectivity significance is added to the set of the seed protein and are 
called **candidate protein**  

We fix the number of iteration then diamond give us all the predicted 
candidate protein following the algorithm 
To validate the disease module we use the threshold that is total number 
of protein to be considered  to bound our disease module we can chose 
our threshold through **biological criterion**  

In biological criterion is use the **slide window approach** in which each 
protein in the slide window is annotated the one which is similar to the 
seed gene are added to our seed gene set as the **true positive**,  the 
size of the slide window is similar to the initial seed protein side 
We perform the functional enrichment analysis to identify the GO terms 
enriched in our list of the initial seed proteins then we see the  candidate 
protein in our sliding window the one that are enriched with GO term of 
the initial seed protein are called true positive and they are added to 
our seed protein set for the slide window approach we use 
hypergeometric test which gives us true positive in each iteration

## SWIMmer V/S DIAMOnD
We get the seed protein of alzheimer and interactome from 
DIAMOnD reference paper analyzed by the **barbasi and co author**
I started from the curated list of seed genes that are **alzheimer** , 
DIAMOnD iteratively adds genes that are significantly connected to the 
seed set. At each iteration, it evaluates all remaining genes in the 
network and selects the one with the most statistically unexpected 
number of connections to the current module. This process continues 
until a predefined number of genes are added that are enrichment 
significantly and those genes are **switch genes** from our swimmer tool result 

The enrichment p-value plotted across iterations reflects how strongly 
the added genes are connected to the seed set compared to random 
expectation. A sharp drop followed by a plateau (as seen around 
iteration 200 in the graph) indicates the optimal module size—beyond 
which added genes may no longer be biologically relevant. 
This plot shows how the **enrichment p-value** changes as DIAMOnD 
adds genes to the disease module over **500 iterations**. Each iteration 
represents one gene added to the module. 

Y-axis: Enrichment p-value (log scale) 
- Measures how statistically significant the added gene is in terms of 
connectivity to the seed set. 
- Lower values (closer to 10⁻³ or 10⁻⁴) mean stronger 
enrichment—the gene is highly connected to the seed genes. 
- The log scale helps visualize small p-values more clearly.
  
 X-axis: Iteration 
- Each point corresponds to the p-value of the gene added at that 
iteration. 
- The algorithm starts with your seed genes and adds one gene per 
iteration based on connectivity significance. 
- Early iterations (1–200): DIAMOnD is adding genes that are 
tightly linked to your disease module and are considered as 
threshold for us to make the disease module 
- Later iterations (200–500): Connectivity weakens, and added 
genes may not be as biologically meaningful. 
- The dashed line helps us decide how many genes to keep for 
downstream analysis

“A substantial proportion of SWIM‑identified switch genes overlapped 
with the list of the candidate protein formed by diamond , indicating 
strong biological relevance. When DIAMOnD was applied to expand the 
disease module, the algorithm successfully recovered all true‑positive 
switch genes. This convergence between expression‑based and 
topology‑based methods reinforces the robustness of our identified gene 
set and highlights their central role in the alzheimer's disease”

<img width="875" height="481" alt="image" src="https://github.com/user-attachments/assets/23101d3b-9232-4604-924b-680a011cee8f" />


