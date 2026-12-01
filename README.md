# POSTRE
POSTRE: Prediction Of STRuctural variant Effects

<ul>
      <li><a href="#ExplanationPOSTRE">What is POSTRE?</a></li>
      <li><a href="#UsingPOSTRE">How to use POSTRE?</a></li>
      <li><a href="#Installation">How to install and run POSTRE?</a> (<b>New: online version available</b>)</li>
      <li><a href="#Rfunction">Using POSTRE as an R function</a> (alternative to usage with graphical user interface)</li>
      <li><a href="#UpdatesHistory">Update history</a></li>
      <li><a href="#Help">Can we help you?</a></li>
</ul>



<h2 id="ExplanationPOSTRE"> <b>What is POSTRE?</b> </h2>

 <div>
POSTRE is a software developed to <b style='color:#1D3354;'>predict the pathogenic impact of Structural Variants (SVs)</b>. POSTRE aims to identify the genes responsible for the disease together with the pathological mechanism. The software determines the SV associated pathogenic events <b style='color:#1D3354;'>in space and time</b> through performing cell type/tissue specific predictions. POSTRE is able to handle <b style='color:#1D3354;'>long-range (enhancer driven) and coding pathogenic events</b>. Read <a href="https://doi.org/10.1093/nar/gkad225" target="_blank">POSTRE manuscript</a> for more details.
 <br> <br>
</div>

Check the infographic displayed below to see a representation of POSTRE functionality. <b>Click the image to expand it.</b>

![Postre Diagram](Postre_app/www/infografia.png)

<h2 id="UsingPOSTRE">How to use POSTRE?</h2>
POSTRE can be used to analyse Single or Multiple SVs.
<br><br>
<h4>Analysing a Single SV</h4>
Watch POSTRE performance with a real patient in the following <a href="https://youtu.be/EmZYSQwfJm0" target="_blank">YouTube video</a>. Reproduce it in Full Screen and High Quality (1080p) for optimal visualization. For this patient, with BOFS syndrome carrying an inversion <a href="https://pubmed.ncbi.nlm.nih.gov/30982769/" target="_blank">(Laugsch et al., 2019)</a>, POSTRE successfully predicts the loss of TFAP2A expression in neural crest cells through an enhancer disconnection mechanism.
<br><br>

[![Postre BOFS analysis](Postre_app/www/BofsHeatmap.png)](https://youtu.be/EmZYSQwfJm0 "Postre BOFS analysis")

<br><br>

<h4 id="multiSVanalyses">Analysing Multiple SVs</h4>
The Multiple SV Submission box allows the sequential analysis of multiple structural variants (results can be downloaded as txt tables). The SVs may come from just one or multiple patients. One reference genome is selected for the complete batch, and every coordinate and any uploaded user TAD map must use that build. The SVs information has to be uploaded in a specific format. The file format consists of 1 line and 7 columns per structural variant. Each structural variant must contain only two breakpoints. The information associated with each column is provided below:
      <br><br>
      <i>Note: For the case of structural variants happening strictly in one chromosome (deletions, inversions, duplications) the breakpoint 1 is the one associated with a smaller genomic coordinate, and the breakpoint 2 the one associated with a larger genomic coordinate. For translocations, it does not matter.</i>
      <br><br>
      <ul>
      <li>Column 1: Chromosome for the breakpoint 1  </li>
      <li>Column 2: Genomic coordinates in the selected reference genome for the breakpoint 1. When not base pair resolution, provide a comma separated range, e.g. 85092268,85092269.  </li>
      <li>Column 3: Chromosome for the breakpoint 2</li>
      <li>Column 4: Genomic coordinates in the selected reference genome for the breakpoint 2. When not base pair resolution, provide a comma separated range, e.g. 85092268,85092269.</li>
      <li>Column 5: Structural Variant Type. Current options: Inversion, Translocation, Deletion or Duplication.</li>
      <li>Column 6: Comma separated list of phenotypes associated with the structural variant. Both builds support head_neck, limbs, neurodevelopmental, cardiovascular, vision_eye, liver_biliary_system and pituitary. For instance: head_neck,neurodevelopmental,cardiovascular.  </li>
      <li>Column 7: Structural variant unique identifier e.g. (Patient1_SV3)</li>
      </ul> 
      
The data must be stored in a plain text file with column values separated by tabulations
<br><br>
An hg19 example file can be found <a href="https://github.com/vicsanga/Postre/blob/main/testFiles/ExampleMultipleSubmission.tsv" target="_blank">here</a> (to download it: (1) right-click the "Raw" button at the top of the file, (2) select Save Link As…, (3) choose the location on your computer where you want to save the file, and (4) select Save). The existing files in the <a href="https://github.com/vicsanga/Postre/tree/main/testFiles" target="_blank">testFiles</a> folder also use hg19 coordinates. Select hg19 before submitting these files.
<br><br>
Upon the analysis of multiple SVs two main tables are provided. The first one (Results per SV and phenotype) is a table with a pathogenic prediction for each of the SVs and associated phenotypes analyzed. The second one (Results per gene and phenotype) is an aggregation of the pathogenic predictions per gene, phenotype and pathogenic mechanism (coding, long-range). Perform a Multiple SV Submission with one of the test files and check "How to navigate through this page?" section for more details.
<br><br>
A tutorial video showing how to perform and interpret results for a Multiple SV Submission analysis is provided in the following video.

[![Postre MultiSV analysis](Postre_app/www/Multiple_SV.png)](https://youtu.be/UBYoa79hJko "Postre MultiSV analysis")

<br><br>
<h2 id="Installation">How to install and run POSTRE?</h2>

POSTRE can be used either <b>online</b> or by <b>installing and running it on your own computer</b>.

<h3>Option 1. Run POSTRE online</h3>

An online version of POSTRE is available at: <a href="https://postre-tool.csic.es/" target="_blank">postre-tool.csic.es</a>

The online version supports <b>Single SV submissions</b>. For <b>Multiple SV submissions</b>, POSTRE needs to be installed and run on your own computer.

The online version is primarily intended for users who have difficulties installing or running POSTRE on their own computer. If you can run POSTRE locally without any issues, we kindly encourage you to use the local version to help minimize the risk of overloading the server resources.

<br><br>

<h3>Option 2. Install and run POSTRE on your own computer</h3>

<b>Even though you may not have computational skills, do not be afraid! POSTRE installation is very easy.</b> On top of that, once POSTRE is installed, running and using it is as simple as any other desktop application, thanks to its user-friendly graphical interface.

POSTRE is built with the <a href="https://shiny.rstudio.com/" target="_blank">Shiny</a> framework.
Thus, to run POSTRE you only require R (version >=3.5.0).

<h4>2.1 Installing R </h4>

To run POSTRE, R version >=3.5.0 is required.

There is plenty of information available on the internet about how to install R depending on the OS (Windows, Mac, Linux etc.). Usually upon R installation people also install RStudio, which is an integrated development environment to write R code. As a result, most tutorials explain how to install both R and RStudio. However, RStudio is not necessary to run POSTRE. If you need help installing R, different tutorials are provided here:
<br><br>
<ul>
<li><a href="https://www.youtube.com/watch?v=NZxSA80lF1I" target="_blank">Windows Youtube Tutorial </a></li>
<li><a href="https://www.youtube.com/watch?v=LanBozXJjOk" target="_blank">Mac Youtube Tutorial </a></li>
<li><a href="https://www.youtube.com/watch?v=iN0UZ43G6GE"target="_blank">Ubuntu Youtube Tutorial </a></li>
<li><a href="https://www.earthdatascience.org/courses/earth-analytics/document-your-science/setup-r-rstudio/">Web Tutorial for installing R and RStudio in Windows, Mac or Linux </a></li>
</ul>

<h4 id="POSTRElatestVersion">2.2 Running POSTRE Latest Version</h4>
Once R is installed, just execute the following instruction in an R console to run the latest version of POSTRE:
<br><br>

```R
source("https://raw.githubusercontent.com/vicsanga/Postre/main/Postre_wrapper.R")
```

The above instruction installs and loads all the required libraries for POSTRE. If some libraries are missing, R may ask for permission to install them; please allow their installation. The first time that you run POSTRE this action will probably take more time.

If you are not sure about how to do it, you can find me initializing POSTRE from R in the video below!
<br><br>

[![POSTRE running](Postre_app/www/Image_Github_HowToRunPostre.png)](https://youtu.be/Aba3fbivwtM "POSTRE Running")

<br><br>

<h2 id="Rfunction">Using POSTRE as an R function</h2>

If you want to use POSTRE as an R function, and not through its graphical user interface, you can do that by following the steps provided below. Importantly, if you want to use the latest version of POSTRE as an R function, you will have to repeat steps 1 and 2 each time a new version is released. <b>To check for the latest version release date go to <a href="#UpdatesHistory">Update history</a></b>. If you want to be notified when new major releases of the tool are available, please, send a mail to postre.radaiglesiaslab@gmail.com to be added to the notifications mail list.


Steps for using POSTRE as an R function:

<ol>
<li>Download POSTRE repository. For instance, compressed as .zip through the: "Code" GitHub button (green button at the top of this page) and uncompress it after downloading.</li>
<li>In the R script where you want to use POSTRE R function, to load it, do a source of the POSTRE_multiSV.R script (i.e. source("/PathTo/Postre_app/POSTRE_multiSV.R")). This script is located inside of the "Postre_app" folder (script + folder are downloaded in Step 1).</li>

Example:

```R
##This is an R script

##Loading POSTRE R function
source(file = "/home/victor/Downloads/Postre-main/Postre_app/POSTRE_multiSV.R")
```
<li>POSTRE R function, named POSTRE_multiSV(), is already loaded in the R environment. To use it, it requires 3 mandatory arguments.
   <ul>
   <li><b>SVs</b>: Data frame with 7 columns containing the SVs information. Its coordinates must use the build selected with <code>refGenome</code>. The existing files in the GitHub testFiles folder are hg19 examples. More information about how to define the SVs information is given in the <a href="#multiSVanalyses">Analysing Multiple SVs section</a>. </li>
   <li><b>pathTo_Postre_app_Folder</b>: Provide the path to "Postre_app" folder (downloaded in Step 1): i.e.  pathTo_Postre_app_Folder="/home/victor/Downloads/Postre-main/Postre_app/"</li>
   <li><b>refGenome</b>: Reference genome for the complete batch. Specify <code>refGenome = "hg19"</code> or <code>refGenome = "hg38"</code> explicitly; the R function has no default. Existing scripts using the latest version of POSTRE that omit this argument will stop with an error until the correct genome is specified.</li>
   </ul>
   <br>
   Regarding the output, a list with three different elements is provided.
   <ul>
   <li><b>pathogenicityPrediction_per_SV</b>: This table provides a pathogenic prediction for each of the SVs and associated phenotypes analyzed.</li>
   
   <li><b>geneStats_recurrencyAndPathomech</b>: This table contains an aggregation of the pathogenic predictions per gene, phenotype and pathogenic mechanism (coding, long-range).</li>   
   
   <li><b>errors</b>: Contains the ids of the SVs which produced an error (if they occur) during their interpretation.</li>
   </ul>
</li>
<br>
If you want to know more details about the different parameters (mandatory and optional), and output provided by the function, run the function without arguments:

```R
###################################################
##Getting all details about parameters and output
POSTRE_multiSV()
```

Here is a full example using an hg19 test file. It specifies the required <code>refGenome = "hg19"</code> argument:

```R
##############################
## Example of function Usage
##############################

##Loading POSTRE R function (named: POSTRE_multiSV())
source(file = "/home/victor/Downloads/Postre-main/Postre_app/POSTRE_multiSV.R")

#Loading hg19 SV patients
svs_patients<-read.delim(file = "/home/victor/Downloads/Postre-main/testFiles/Table1_LongRange_SVs.tsv",
                sep="\t",
                stringsAsFactors = FALSE,
                header = FALSE)

#Running POSTRE R function with the hg19 build selected explicitly
res_svs<-POSTRE_multiSV(SVs = svs_patients,
                        pathTo_Postre_app_Folder = "/home/victor/Downloads/Postre-main/Postre_app/",
                        refGenome = "hg19")


#Visualizing data frame with pathogenic prediction per SV and associated phenotype
View(res_svs$pathogenicityPrediction_per_SV)
```

</ol>

<br><br>
<h2 id="UpdatesHistory">Update history</h2>

<ul>
<li><b>18/11/2026 hg38 Reference Genome Addition</b>: POSTRE now supports GRCh38/hg38 alongside the previously supported GRCh37/hg19. hg38 is selected by default in the graphical interface. The R function <code>POSTRE_multiSV()</code> requires an explicit <code>refGenome = "hg19"</code> or <code>refGenome = "hg38"</code>; scripts that omit it will stop with an error to prevent analysis against the wrong reference genome.</li>

<li><b>17/08/2026 Online version of POSTRE released</b>: An online version of POSTRE is now available at <a href="https://postre-tool.csic.es/" target="_blank">postre-tool.csic.es</a>. The online version supports Single SV submissions. For Multiple SV submissions, POSTRE needs to be installed and run on the user's own computer. The online version is primarily intended for users who have difficulties installing or running POSTRE locally.</li>

<li><b>23/04/2026 Refinement of intronic variant handling</b>: Before this update, any variant located within the gene body (between the gene TSS and gene TTS) was treated as a potentially truncating variant for the gene containing it. This rule also applied to strictly intronic variants, many of which may have no functional effect.

To reduce this potential source of false positives, this rule has now been refined. In the new version, only variants overlapping or disrupting the coding sequence of a gene are marked as potentially truncating. This refinement also makes it possible to identify intronic variants with long-range (enhancer-mediated) effects on the gene containing the variant.

One illustrative example involves the DSCAM gene. In an autism patient, an intronic deletion identified within DSCAM was found to downregulate this gene through the deletion of several enhancers (<a href="https://pubmed.ncbi.nlm.nih.gov/26749308/" target="_blank">link to manuscript</a>). To check the POSTRE prediction for this deletion, select hg19, enter the following coordinates: chr21 42016189 42030325, and select the Neurodevelopmental phenotype category. A simplified graphical abstract generated by POSTRE for this case can also be viewed <a href="https://raw.githubusercontent.com/vicsanga/Postre/refs/heads/main/Postre_app/www/DSCAM_Intronic_EnhancerDeletion.png" target="_blank">here</a>.</li>


<li><b>09/01/2026 Pituitary data addition</b>: Genomic data from Adult Pituitary has been incorporated. For more information check the associated <a href="https://www.nature.com/articles/s41525-025-00548-7" target="_blank">manuscript</a>.</li>

<li><b>12/02/2025 Liver data addition</b>: Genomic data from Adult Liver has been incorporated.</li>

<li><b>11/09/2024 Vision-Eye data addition</b>: Genomic data from Retina and Retina pigment epithelium has been incorporated.</li>

</ul>

<br><br>
<h2 id="Help">Can we help you?</h2>
If you are experiencing some trouble, or you just want to contact us for any reason, please send a mail to postre.radaiglesiaslab@gmail.com. 

<br><br>
