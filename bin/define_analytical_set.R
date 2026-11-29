# Exact top-level assignments for isolated score replay.

parse_paf <- function(path){
  lines<-readLines(path,warn=FALSE); if(!length(lines))return(data.frame())
  dplyr::bind_rows(lapply(lines,function(s){f<-strsplit(s,"\t",fixed=TRUE)[[1]];tags<-f[-seq_len(12)];cg<-get_paf_tag(tags,"cg","Z");cc<-parse_cigar_counts(cg)
    data.frame(filename=paste0(sub("\\|.*$","",f[1]),".ab1"),qstart=as.integer(f[3]),qend=as.integer(f[4]),strand=f[5],ref=f[6],rstart=as.integer(f[8])+1L,rend=as.integer(f[9]),matches=as.integer(f[10]),block=as.integer(f[11]),mapq=as.integer(f[12]),score=suppressWarnings(as.numeric(get_paf_tag(tags,"AS","i"))),type=get_paf_tag(tags,"tp","A"),aligned=cc[["query"]],identity=as.integer(f[10])/as.integer(f[11]))
  }))
}

best <- function(x){if(!nrow(x))return(NULL);x[order(-replace(x$score,is.na(x$score),-Inf),-x$aligned,-x$mapq),][1,]}

read_table_from_pafs <- function(mt_path,nuc_path,met){
  mt<-parse_paf(mt_path);nu<-parse_paf(nuc_path);mt<-mt[is.na(mt$type)|mt$type!="S",];nu<-nu[is.na(nu$type)|nu$type!="S",]
  dplyr::bind_rows(lapply(seq_len(nrow(met)),function(i){m<-met[i,];a<-mt[mt$filename==m$filename,];n<-nu[nu$filename==m$filename,];ba<-best(a);bn<-best(n);mm<-!is.null(ba);nm<-!is.null(bn)
    circular<-nrow(a)>1&&m$locus=="DLOOP"&&length(unique(a$strand))==1&&any(a$rstart<=576)&&any(a$rend>=16024)
    complex<-nrow(a)>1&&!circular||nrow(n)>1; al<-if(mm)min(m$trimmed_length,sum(a$aligned))else NA_real_;mi<-if(mm)sum(a$matches)/sum(a$block)else NA_real_;ms<-if(mm)sum(a$score,na.rm=TRUE)else NA_real_;nal<-if(nm)bn$aligned else NA_real_;ni<-if(nm)bn$identity else NA_real_;ns<-if(nm)bn$score else NA_real_
    data.frame(filename=m$filename,candidate_subject_id=m$candidate_subject_id,group=m$group,locus=m$locus,trimmed_length=m$trimmed_length,mtdna_mapped=mm,mtdna_aligned_query_bases=al,mtdna_query_coverage=if(mm)al/m$trimmed_length else NA,mtdna_identity=mi,mtdna_alignment_score=ms,nuclear_mapped=nm,nuclear_aligned_query_bases=nal,nuclear_query_coverage=if(nm)nal/m$trimmed_length else NA,nuclear_identity=ni,nuclear_alignment_score=ns,delta_identity=mi-ni,delta_query_coverage=if(mm&&nm)(al-nal)/m$trimmed_length else NA,delta_aligned_query_bases=al-nal,complex_alignment=complex,expected_locus_overlap=mm)
  }))
}
