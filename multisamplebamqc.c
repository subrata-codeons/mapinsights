#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <unistd.h>
#include "bam.h"

void multisamplebamqc_help()
 {
   fprintf(stderr, "\n");
   fprintf(stderr, "Usage: mapinsights multisample-bamqc -i folder_path.list [-w width] [-H height]\n\n");
   fprintf(stderr, "Options:\n");
   fprintf(stderr, "  -i FILE    Two-column tab-separated file: <sample_id>\\t<bamqc_output_folder>\n");
   fprintf(stderr, "  -w FLOAT   PDF width in inches (default: 10)\n");
   fprintf(stderr, "  -H FLOAT   PDF height in inches (default: 8)\n");
   fprintf(stderr, "  -h         Show this help message\n\n");
   fprintf(stderr, "About input file structure:\n");
   fprintf(stderr, "folder_path.list file containing a list of bamqc output folder path, one per line.\n\n");
   fprintf(stderr, "There are two tab separated columns in the input file (folder_path.list), \n");
   fprintf(stderr, "first column should be sample_id and the second column should be the path to \n");
   fprintf(stderr, "bamqc output folder. Example structure of the file is given below:\n\n");
   fprintf(stderr, " [sample1	path_to_bamqc_output_folder_of_sample1]\n");
   fprintf(stderr, " [sample2	path_to_bamqc_output_folder_of_sample2]\n");
   fprintf(stderr, " [  .	       .                                      ]\n");
   fprintf(stderr, " [  .	       .                                      ]\n");
   fprintf(stderr, " [sampleN	path_to_bamqc_output_folder_of_sampleN]\n");
   fprintf(stderr, "\n");
 }

typedef struct {
 char *input_file;
 double pdf_width;
 double pdf_height;
} pramtr;

int main_multisamplebamqc(int argc,char *argv[])
 {
 
      FILE *fp1, *fp2;
   FILE *fp1_t, *fp1_p, *fp2_t, *fp2_p, *fp3_t, *fp3_p;
   FILE *fp4_t, *fp4_p, *fp5_t, *fp5_p, *fp6_t, *fp6_p;
   int i, j, n, line_no = 0;
   char ch, line_buf[6144], sam_id[1024], pth[5000], fl_pth[5100];
   char col1[1000][100], col2[1000][100], outfn[500];
   float column2[12];
   
   pramtr *pmtr = calloc(1, sizeof(pramtr));
   pmtr->pdf_width = 10.0;
   pmtr->pdf_height = 8.0;
   
   while ((n = getopt(argc, argv, "i:w:H:h")) >= 0) {
		switch (n) {
			 case 'i': pmtr->input_file = optarg; break; // Input sample list
			 case 'w': pmtr->pdf_width = atof(optarg); break;
			 case 'H': pmtr->pdf_height = atof(optarg); break;
			 case 'h': multisamplebamqc_help(); return 1; break;
                        }
	}
	if (argc == 1 || !pmtr->input_file) {multisamplebamqc_help(); return 1;}
   if (pmtr->pdf_width <= 0) pmtr->pdf_width = 10.0;
   if (pmtr->pdf_height <= 0) pmtr->pdf_height = 8.0;
   
   if(access(pmtr->input_file, F_OK) == -1) {fprintf(stderr, "Error: Input file '%s' does not exist.\n", pmtr->input_file); return 1;}
   
   fp1 = fopen(pmtr->input_file, "r");
   fp1_t = fopen("GC-content_temp.txt", "w");
   fp1_p = fopen("GC-content_temp-plot.txt", "w");
   fp2_t = fopen("I-Size_temp.txt", "w");
   fp2_p = fopen("I-Size_temp-plot.txt", "w");
   fp3_t = fopen("MapQ_temp.txt", "w");
   fp3_p = fopen("MapQ_temp-plot.txt", "w");
   fp4_t = fopen("Cycle_temp.txt", "w");
   fp4_p = fopen("Cycle_temp-plot.txt", "w");
   fp5_t = fopen("Mismatch-content_temp.txt", "w");
   fp5_p = fopen("Mismatch-content_temp-plot.txt", "w");
   fp6_t = fopen("Substitution-categories_temp.txt", "w");
   fp6_p = fopen("Substitution-categories_temp-plot.txt", "w");
   fprintf(fp1_p,"A	B	samples\n");
   fprintf(fp2_p,"A	B	samples\n");
   fprintf(fp3_p,"A	B	samples\n");
   fprintf(fp4_p,"A	B	samples\n");
   fprintf(fp5_p,"A	B	samples\n");
   fprintf(fp6_p,"A	B	samples\n");
   while(fgets(line_buf, sizeof(line_buf), fp1) != NULL)
   {
    line_no++;
    size_t len = strlen(line_buf);
    while (len > 0 && (line_buf[len - 1] == '\n' || line_buf[len - 1] == '\r')) {
      line_buf[--len] = '\0';
    }
    if (len == 0) continue;

    char *tab = strchr(line_buf, '\t');
    if (!tab || tab == line_buf || *(tab + 1) == '\0') {
      fprintf(stderr, "Error: line %d in '%s' must have two tab-separated columns (<sample_id>\\t<bamqc_folder>).\n", line_no, pmtr->input_file);
      fclose(fp1);
      return 1;
    }
    *tab = '\0';
    strncpy(sam_id, line_buf, sizeof(sam_id) - 1);
    sam_id[sizeof(sam_id) - 1] = '\0';
    strncpy(pth, tab + 1, sizeof(pth) - 1);
    pth[sizeof(pth) - 1] = '\0';
    
    printf("%s	%s\n",sam_id, pth);
    //printf("Level1\n");
    sprintf(fl_pth, "%s/logs/Overall_GC_dist.txt", pth);
    //printf("Level2\n");
    if(access(fl_pth, F_OK) == -1) {printf("Unable to locate bamqc output file in given location.\n"); return 1;}
    
    fp2 = fopen(fl_pth, "r");
    //printf("Level3 : %s\n", fl_pth);
    while((ch=fgetc(fp2)) != '\n');
    n=0;
    //printf("Level4\n");
    while((ch=fgetc(fp2)) != EOF){
    //printf("%c",ch);
    i=0;
    col1[n][i]=ch; i++;
    while(((ch=fgetc(fp2)) != '\t'))
    {
      col1[n][i]=ch; i++;
    }
    col1[n][i]='\0';
    i=0;
    
    while(((ch=fgetc(fp2)) != '\n'))
    {
      col2[n][i]=ch; i++;
    }
    col2[n][i]='\0';
    
    //printf("Level5 :  %d	%s	%s\n", n, col1[n], col2[n]);
    n++;
    }
    fclose(fp2);
    //printf("Level6\n");
    fprintf(fp1_t,"%s", sam_id);
    for(i=0; i<n;i++)
    {
      fprintf(fp1_t, "	%s", col2[i]);
      fprintf(fp1_p, "%s	%s	%s\n", col1[i], col2[i], sam_id);
    }
    fprintf(fp1_t,"\n");
    
    
    ////////////Insert-size/////////////////
    fl_pth[0]='\0';
    sprintf(fl_pth, "%s/logs/Overall_Insertsize_dist.txt", pth);
    if(access(fl_pth, F_OK) == -1) {printf("Unable to locate bamqc output file in given location.\n"); return 1;}
    
    
    fp2 = fopen(fl_pth, "r");
    //printf("Level3 : %s\n", fl_pth);
    while((ch=fgetc(fp2)) != '\n');
    n=0;
    //printf("Level4\n");
    while((ch=fgetc(fp2)) != EOF){
    //printf("%c",ch);
    i=0;
    col1[n][i]=ch; i++;
    while(((ch=fgetc(fp2)) != '\t'))
    {
      col1[n][i]=ch; i++;
    }
    col1[n][i]='\0';
    i=0;
    
    while(((ch=fgetc(fp2)) != '\n'))
    {
      col2[n][i]=ch; i++;
    }
    col2[n][i]='\0';
    
    //printf("Level5 :  %d	%s	%s\n", n, col1[n], col2[n]);
    n++;
    }
    fclose(fp2);
    //printf("Level6\n");
    fprintf(fp2_t,"%s", sam_id);
    for(i=0; i<n;i++)
    {
      fprintf(fp2_t, "	%s", col2[i]);
      fprintf(fp2_p, "%s	%s	%s\n", col1[i], col2[i], sam_id);
    }
    fprintf(fp2_t,"\n");
    //////////////Insert-size end//////////////////////////
    
    ////////////MapQ/////////////////
    fl_pth[0]='\0';
    sprintf(fl_pth, "%s/logs/Overall_Mappingquality_bin_dist.txt", pth);
    if(access(fl_pth, F_OK) == -1) {printf("Unable to locate bamqc output file in given location.\n"); return 1;}
    
    
    fp2 = fopen(fl_pth, "r");
    //printf("Level3 : %s\n", fl_pth);
    while((ch=fgetc(fp2)) != '\n');
    n=0;
    //printf("Level4\n");
    while((ch=fgetc(fp2)) != EOF){
    //printf("%c",ch);
    i=0;
    col1[n][i]=ch; i++;
    while(((ch=fgetc(fp2)) != '\t'))
    {
      col1[n][i]=ch; i++;
    }
    col1[n][i]='\0';
    i=0;
    
    while(((ch=fgetc(fp2)) != '\n'))
    {
      col2[n][i]=ch; i++;
    }
    col2[n][i]='\0';
    
    //printf("Level5 :  %d	%s	%s\n", n, col1[n], col2[n]);
    n++;
    }
    fclose(fp2);
    //printf("Level6\n");
    fprintf(fp3_t,"%s", sam_id);
    for(i=0; i<n;i++)
    {
      fprintf(fp3_t, "	%s", col2[i]);
      fprintf(fp3_p, "%s	%s	%s\n", col1[i], col2[i], sam_id);
    }
    fprintf(fp3_t,"\n");
    //////////////MapQ end//////////////////////////
    
    ////////////Cycle/////////////////
    fl_pth[0]='\0';
    sprintf(fl_pth, "%s/logs/Overall_ReadposTotal_SN_MM.txt", pth);
    if(access(fl_pth, F_OK) == -1) {printf("Unable to locate bamqc output file in given location.\n"); return 1;}
    
    
    fp2 = fopen(fl_pth, "r");
    //printf("Level3 : %s\n", fl_pth);
    while((ch=fgetc(fp2)) != '\n');
    n=0;
    //printf("Level4\n");
    while((ch=fgetc(fp2)) != EOF){
    //printf("%c",ch);
    i=0;
    col1[n][i]=ch; i++;
    while(((ch=fgetc(fp2)) != '\t'))
    {
      col1[n][i]=ch; i++;
    }
    col1[n][i]='\0';
    i=0;
    
    while(((ch=fgetc(fp2)) != '\n'))
    {
      col2[n][i]=ch; i++;
    }
    col2[n][i]='\0';
    
    //printf("Level5 :  %d	%s	%s\n", n, col1[n], col2[n]);
    n++;
    }
    fclose(fp2);
    //printf("Level6\n");
    fprintf(fp4_t,"%s", sam_id);
    for(i=0; i<n;i++)
    {
      fprintf(fp4_t, "	%s", col2[i]);
      fprintf(fp4_p, "p%s	%s	%s\n", col1[i], col2[i], sam_id);
    }
    fprintf(fp4_t,"\n");
    //////////////Cycle end//////////////////////////
    
    ////////////Mismatch-content/////////////////
    fl_pth[0]='\0';
    sprintf(fl_pth, "%s/logs/Overall_SN_MM.txt", pth);
    if(access(fl_pth, F_OK) == -1) {printf("Unable to locate bamqc output file in given location.\n"); return 1;}
    
    
    fp2 = fopen(fl_pth, "r");
    //printf("Level3 : %s\n", fl_pth);
    while((ch=fgetc(fp2)) != '\n');
    n=0;
    //printf("Level4\n");
    while((ch=fgetc(fp2)) != EOF){
    //printf("%c",ch);
    i=0;
    col1[n][i]=ch; i++;
    while(((ch=fgetc(fp2)) != '\t'))
    {
      col1[n][i]=ch; i++;
    }
    col1[n][i]='\0';
    i=0;
    
    while(((ch=fgetc(fp2)) != '\n'))
    {
      col2[n][i]=ch; i++;
    }
    col2[n][i]='\0';
    
    //printf("Level5- Mismatch-content :  %d	%s	%s\n", n, col1[n], col2[n]);
    n++;
    }
    fclose(fp2);
    //printf("Level6\n");
    fprintf(fp5_t,"%s", sam_id);
    for(i=0; i<n;i++)
    {
      fprintf(fp5_t, "	%s", col2[i]);
      fprintf(fp5_p, "%s	%s	%s\n", col1[i], col2[i], sam_id);
    }
    fprintf(fp5_t,"\n");
    //////////////Mismatch-content end//////////////////////////
    
    ////////////Substitution-categories/////////////////
    fl_pth[0]='\0';
    sprintf(fl_pth, "%s/logs/Overall_BaseChange_SN_MM.txt", pth);
    if(access(fl_pth, F_OK) == -1) {printf("Unable to locate bamqc output file in given location.\n"); return 1;}
    
    
    fp2 = fopen(fl_pth, "r");
    //printf("Level3 : %s\n", fl_pth);
    while((ch=fgetc(fp2)) != '\n');
    n=0;
    //printf("Level4\n");
    while((ch=fgetc(fp2)) != EOF){
    //printf("%c",ch);
    i=0;
    col1[n][i]=ch; i++;
    while(((ch=fgetc(fp2)) != '\t'))
    {
      col1[n][i]=ch; i++;
    }
    col1[n][i]='\0';
    i=0;
    
    fscanf(fp2, "%f", &column2[n]);
    ch=fgetc(fp2);
    //printf("Level5 :  %d	%s	%s\n", n, col1[n], col2[n]);
    n++;
    }
    fclose(fp2);
    //printf("Level6\n");
    
    for(i=0; i<n;i++)
    {
            fprintf(fp6_p, "%s	%f	%s\n", col1[i], column2[i], sam_id);
    }
    fprintf(fp6_t,"%s", sam_id);
    if(column2[7] > column2[9]) {fprintf(fp6_t,"	%f", (column2[7] - column2[9]));} else {fprintf(fp6_t,"	%f", (column2[9] - column2[7]));}
    if(column2[2] > column2[4]) {fprintf(fp6_t,"	%f", (column2[2] - column2[4]));} else {fprintf(fp6_t,"	%f", (column2[4] - column2[2]));}
    if(column2[1] > column2[5]) {fprintf(fp6_t,"	%f", (column2[1] - column2[5]));} else {fprintf(fp6_t,"	%f", (column2[5] - column2[1]));}
    if(column2[6] > column2[10]) {fprintf(fp6_t,"	%f", (column2[6] - column2[10]));} else {fprintf(fp6_t,"	%f", (column2[10] - column2[6]));}
    if(column2[0] > column2[3]) {fprintf(fp6_t,"	%f", (column2[0] - column2[3]));} else {fprintf(fp6_t,"	%f", (column2[3] - column2[0]));}
    if(column2[8] > column2[11]) {fprintf(fp6_t,"	%f", (column2[8] - column2[11]));} else {fprintf(fp6_t,"	%f", (column2[11] - column2[8]));}
    fprintf(fp6_t,"\n");
    //////////////Substitution-categories end//////////////////////////
   }
   fclose(fp1);
   
   fclose(fp1_t);
   fclose(fp1_p);
   fclose(fp2_t);
   fclose(fp2_p);
   fclose(fp3_t);
   fclose(fp3_p);
   fclose(fp4_t);
   fclose(fp4_p);
   fclose(fp5_t);
   fclose(fp5_p);
   fclose(fp6_t);
   fclose(fp6_p);
   
   fp1 = fopen("mapinsights_multisample_bamqc_v1.r","w");
   fprintf(fp1,"library(\"ggplot2\")\n");
   fprintf(fp1,"library(\"ggdendro\")\n");
   fprintf(fp1,"library(\"gridExtra\")\n");
   fprintf(fp1,"safe_cluster_and_plot <- function(tbl, plt, dg2, order_file, cluster_title) {\n");
   fprintf(fp1,"  if (length(unique(plt$samples)) > 20) {\n");
   fprintf(fp1,"    dg2 <- dg2 + theme(legend.position = \"none\")\n");
   fprintf(fp1,"  }\n");
   fprintf(fp1,"  mat <- as.matrix(tbl)\n");
   fprintf(fp1,"  mat[!is.finite(mat)] <- NA\n");
   fprintf(fp1,"  bad_rows <- apply(mat, 1, function(r) all(is.na(r)))\n");
   fprintf(fp1,"  if (any(bad_rows)) {\n");
   fprintf(fp1,"    warning(sprintf(\"Excluding sample(s) with all-NA values from %%s: %%s\", cluster_title, paste(rownames(mat)[bad_rows], collapse=\", \")))\n");
   fprintf(fp1,"    mat <- mat[!bad_rows, , drop=FALSE]\n");
   fprintf(fp1,"  }\n");
   fprintf(fp1,"  if (nrow(mat) >= 2) {\n");
   fprintf(fp1,"    d <- suppressWarnings(dist(mat, method = \"euclidean\"))\n");
   fprintf(fp1,"    if (any(!is.finite(d))) {\n");
   fprintf(fp1,"      dmat <- as.matrix(d)\n");
   fprintf(fp1,"      keep <- rowSums(!is.finite(dmat)) == 0\n");
   fprintf(fp1,"      if (any(!keep)) {\n");
   fprintf(fp1,"        warning(sprintf(\"Excluding sample(s) causing NA distances in %%s: %%s\", cluster_title, paste(rownames(mat)[!keep], collapse=\", \")))\n");
   fprintf(fp1,"        mat <- mat[keep, , drop=FALSE]\n");
   fprintf(fp1,"      }\n");
   fprintf(fp1,"      if (nrow(mat) >= 2) d <- dist(mat, method = \"euclidean\")\n");
   fprintf(fp1,"    }\n");
   fprintf(fp1,"  }\n");
   fprintf(fp1,"  gg2 <- ggplot_gtable(ggplot_build(dg2))\n");
   fprintf(fp1,"  if (nrow(mat) >= 2 && all(is.finite(d))) {\n");
   fprintf(fp1,"    hc <- hclust(d, method = \"ward.D\")\n");
   fprintf(fp1,"    write.table(hc$labels[hc$order], file = order_file, row.names=FALSE, col.names=FALSE, sep=\"\\t\", quote = FALSE)\n");
   fprintf(fp1,"    dg1 <- ggdendrogram(hc) + ggtitle(cluster_title)\n");
   fprintf(fp1,"    gg1 <- ggplot_gtable(ggplot_build(dg1))\n");
   fprintf(fp1,"    grid.arrange(gg2, gg1)\n");
   fprintf(fp1,"  } else {\n");
   fprintf(fp1,"    warning(sprintf(\"Skipping dendrogram for %%s: fewer than 2 valid samples after excluding NA distances.\", cluster_title))\n");
   fprintf(fp1,"    grid.arrange(gg2)\n");
   fprintf(fp1,"  }\n");
   fprintf(fp1,"}\n");
   fprintf(fp1,"pdf(\"Mulit-sample_bamqc_output.pdf\", width=%.2f, height=%.2f)\n", pmtr->pdf_width, pmtr->pdf_height);

   fprintf(fp1,"tbl <- read.table(\"GC-content_temp.txt\", header = FALSE, sep = \"\\t\", row.names=1)\n");
   fprintf(fp1,"plt <- read.table(\"GC-content_temp-plot.txt\", header = TRUE, sep = \"\\t\")\n");
   fprintf(fp1,"dg2 <- ggplot(data=plt, aes(x=A, y=B, group=samples)) + geom_line(aes(color = samples)) + xlab(\"GC content (%%)\") + ylab(\"reads(%%)\") + ggtitle(\"All samples - GC-content distribution\")\n");
   fprintf(fp1,"safe_cluster_and_plot(tbl, plt, dg2, \"GC-content_sample-clustering-order.txt\", \"Clustering based on GC-content distribution\")\n");

   fprintf(fp1,"tbl <- read.table(\"I-Size_temp.txt\", header = FALSE, sep = \"\\t\", row.names=1)\n");
   fprintf(fp1,"plt <- read.table(\"I-Size_temp-plot.txt\", header = TRUE, sep = \"\\t\")\n");
   fprintf(fp1,"dg2 <- ggplot(data=plt, aes(x=A, y=B, group=samples)) + geom_line(aes(color = samples)) + xlab(\"insert size (bp)\") + ylab(\"number of reads\") + ggtitle(\"All samples - insert-size distribution\")\n");
   fprintf(fp1,"safe_cluster_and_plot(tbl, plt, dg2, \"Insert-size_sample-clustering-order.txt\", \"Clustering based on insert-size distribution\")\n");

   fprintf(fp1,"tbl <- read.table(\"MapQ_temp.txt\", header = FALSE, sep = \"\\t\", row.names=1)\n");
   fprintf(fp1,"plt <- read.table(\"MapQ_temp-plot.txt\", header = TRUE, sep = \"\\t\")\n");
   fprintf(fp1,"dg2 <- ggplot(data=plt, aes(x=A, y=B, group=samples)) + geom_bar(stat=\"identity\", position = \"dodge\", aes(color = samples)) + xlab(\"mapping quality bin\") + ylab(\"reads(%%)\") + ggtitle(\"All samples - mapping-quality distribution\")\n");
   fprintf(fp1,"safe_cluster_and_plot(tbl, plt, dg2, \"Mapping-quality_sample-clustering-order.txt\", \"Clustering based on mapping-quality distribution\")\n");

   fprintf(fp1,"tbl <- read.table(\"Mismatch-content_temp.txt\", header = FALSE, sep = \"\\t\", row.names=1)\n");
   fprintf(fp1,"plt <- read.table(\"Mismatch-content_temp-plot.txt\", header = TRUE, sep = \"\\t\")\n");
   fprintf(fp1,"mmodr <- c(\"1\",\"2\",\"3\",\"4\",\">=5\")\n");
   fprintf(fp1,"dg2 <- ggplot(data=plt, aes(x=A, y=B, group=samples)) + geom_bar(stat=\"identity\", position = \"dodge\", aes(color = samples)) + scale_x_discrete(limits = mmodr) + xlab(\"mismatch counts\") + ylab(\"reads(%%)\") + ggtitle(\"All samples - mismatch-content distribution\")\n");
   fprintf(fp1,"safe_cluster_and_plot(tbl, plt, dg2, \"Mismatch-content_sample-clustering-order.txt\", \"Clustering based on mismatch-content distribution\")\n");

   fprintf(fp1,"tbl <- read.table(\"Substitution-categories_temp.txt\", header = FALSE, sep = \"\\t\", row.names=1)\n");
   fprintf(fp1,"plt <- read.table(\"Substitution-categories_temp-plot.txt\", header = TRUE, sep = \"\\t\")\n");
   fprintf(fp1,"morder <- c(\"C>T\",\"G>A\",\"A>G\",\"T>C\",\"A>C\",\"T>G\",\"C>A\",\"G>T\",\"A>T\",\"T>A\",\"C>G\",\"G>C\")\n");
   fprintf(fp1,"dg2 <- ggplot(plt, aes(x=A, y=B)) + geom_boxplot(fill='orange', color=\"gray30\") + geom_jitter(position=position_jitter(0.2)) + scale_x_discrete(limits = morder) + xlab(\"change\") + ylab(\"change(%%)\") + ggtitle(\"All samples - distribution of substitution-categories\")\n");
   fprintf(fp1,"safe_cluster_and_plot(tbl, plt, dg2, \"Substitution-categories_sample-clustering-order.txt\", \"Clustering based on distribution of substitution-categories\")\n");

   fprintf(fp1,"tbl <- read.table(\"Cycle_temp.txt\", header = FALSE, sep = \"\\t\", row.names=1, col.names = paste0(\"V\",seq_len(max(count.fields(\"Cycle_temp.txt\", sep = \"\\t\")))), fill = TRUE)\n");
   fprintf(fp1,"plt <- read.table(\"Cycle_temp-plot.txt\", header = TRUE, sep = \"\\t\")\n");
   fprintf(fp1,"plt$A <- factor(plt$A, levels = unique(plt$A))\n");
   fprintf(fp1,"dg2 <- ggplot(plt, aes(x=A, y=B)) + geom_boxplot(fill='deepskyblue1') + theme(axis.text.x = element_text(angle = 90)) + xlab(\"read position (bp)\") + ylab(\"reads having mismatches (%%)\") + ggtitle(\"All samples - distribution of per-cycle substitution rate\")\n");
   fprintf(fp1,"safe_cluster_and_plot(tbl, plt, dg2, \"Per-cycle_sample-clustering-order.txt\", \"Clustering based on per-cycle substitution rate\")\n");

   fprintf(fp1,"dev.off()\n");

fclose(fp1);
      int systemRet = system("R CMD BATCH mapinsights_multisample_bamqc_v1.r");
if(systemRet == -1){printf("Fail\n\n");}
      systemRet = system("rm -f mapinsights_multisample_bamqc_v1.* *.RData");
if(systemRet == -1){printf("Fail\n\n");}
      systemRet = system("rm -f Rplots.pdf Cycle_temp.txt I-Size_temp.txt Mismatch-content_temp.txt GC-content_temp.txt MapQ_temp.txt Substitution-categories_temp.txt");
if(systemRet == -1){printf("Fail\n\n");}
      systemRet = system("rm -f Cycle_temp-plot.txt I-Size_temp-plot.txt Mismatch-content_temp-plot.txt GC-content_temp-plot.txt MapQ_temp-plot.txt Substitution-categories_temp-plot.txt");
if(systemRet == -1){printf("Fail\n\n");}
      
       
}

