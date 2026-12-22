#' Read FASTA file
#' @param path Path of FASTA file
#' @return List of captured sequences
#' @export 
read.fasta <- function(path) {
                lines <- readLines(path)
                seq <- character()
                num <- 0

                for(l in lines)
                    {if(startsWith(l, ">"))
                        {num <- num + 1
                        seq[num] <- ""}
                    else
                        {seq[num] <- paste0(seq[num], l)}
                    }

                valid_nucl <- c("A", "T", "C", "G", "N")
                seq_list <- list()

                for(i in seq_len(num))
                    {seq_clean <- toupper(gsub("\\s", "", seq[i]))
                     seq_split <- strsplit(seq_clean, "")[[1]]

                     if(all(seq_split %in% valid_nucl))
                        {print("Valid sequence.")
                    }else
                        {print("Invalid nucleotides.")}
                    seq_list[[i]] <- seq_split
                    }

                return(seq_list)            
}

#' Read text file.
#' @param path Path of the file without header.
#' @return character vector of the single sequence
#' @export 

read.file <- function(path) {
                lines <- readLines(path)

                seq_clean <- toupper(gsub("\\s", "", paste(lines, collapse = "")))

                seq_split <- strsplit(seq_clean, "")[[1]]

                valid_nucl <- c("A", "T", "C", "G", "N")

                if(all(seq_split %in% valid_nucl))
                    {print("Valid sequence.")

                }else
                    {print("Invalid nucleotides.")}

                return(seq_split)
}   

#' Detection of ATG-initiated ORFs.
#' @param seq_split Character vector of a single sequence
#' @return Dataframe including start, stop coordinates and strand per candidate ORF.
#' @export 

detect.orf <- function(seq_split){
                starting_codons <- character()
                starting_codons_reversed <- character()

                for(i in seq_len(length(seq_split) - 2))
                    {current_nuc <- seq_split[i]

                    if(seq_split[i] == "A" && seq_split[i+1] == "T" && seq_split[i+2] == "G")
                        {starting_codons <- c(starting_codons, i)}

                    else if(seq_split[i] == "C" && seq_split[i+1] == "A" && seq_split[i+2] == "T")
                        {starting_codons_reversed <- c(starting_codons_reversed, i+2)}
                    }

                stop_codons <- c("TAG", "TAA", "TGA")
                stop_codons_reversed <- c("CTA", "TTA", "TCA")
                candidate <- data.frame()

                for(z in seq_along(starting_codons))
                    {x <- as.numeric(starting_codons[z])
                     position <- x+3

                     while(position + 2 <= length(seq_split))
                        {if(paste(seq_split[position : (position +2)], collapse = "") %in% stop_codons)
                            {candidate <- rbind(candidate, data.frame(start = x, stop = position + 2, strand = "+"))
                                break
                            }

                        position <- position + 3
                        }
                    }


                for(z in seq_along(starting_codons_reversed))
                    {x <- as.numeric(starting_codons_reversed[z])
                     position <- x-3

                     while(position - 2 >= 1)
                        {if(paste(seq_split[(position - 2) : position], collapse = "") %in% stop_codons_reversed)
                            {candidate <- rbind(candidate, data.frame(start = x, stop = position - 2, strand = "-"))
                                break
                            }
                        position <- position - 3
                        }
                    }

                return(candidate)
}

#' Extracting the sequences of each ORF
#' @param candidate Dataframe resulted from detect.orf() or non.aug.orf()
#' @param seq_split character vector of a single sequence
#' @return Dataframe with ORF info
#' @export 

seq.orfs <- function(candidate, seq_split) {
                candidate$seq <- character(nrow(candidate))

                for(c in seq_len(nrow(candidate)))
                    {start <- candidate$start[c]
                     end <- candidate$stop[c]

                     if(candidate$strand[c] == "+")
                        {candidate$seq[c] <- paste(seq_split[start:end], collapse = "")
                    }else
                        {candidate$seq[c] <- paste(rev(seq_split[end:start]), collapse = "")}
                    }

                candidate$orfs <- trimws(gsub("(.{3})", "\\1 ", candidate$seq))

                candidate$codon_number <- nchar(candidate$seq) / 3
                return(candidate)
}

#' Filtering ORFs by length, 100 or more nucleotides,
#' @param candidate Dataframe with the seq column (derived by seq.orfs())
#' @return Filtered Dataframe.
#' @export 

fun.orfs <- function(candidate) {
                candidate_filtered <- candidate[nchar(candidate$seq) >= 100, , drop = FALSE]
                return(candidate_filtered)
                return(candidate_filtered)
}

#' Detect GTG/TTG initiating codon ORFs.
#' @param seq_split Character vector of a single sequence
#' @return Dataframe with start, stop coordinates and strand information per candidate ORF.
#' @export 

non.aug.orf <- function(seq_split) {
                    starting_codons <- character()
                    starting_codons_reversed <- character()

                    for(i in seq_len(length(seq_split) - 2))
                        {current_nuc <- seq_split[i]

                         if((seq_split[i] == "G" || seq_split[i] == "T" ) && seq_split[i+1] == "T" && seq_split[i+2] == "G")
                            {starting_codons <- c(starting_codons, i)}
                         else if((seq_split[i] == "C" || seq_split[i] == "A" ) && seq_split[i+1] == "C" && seq_split[i+2] == "A")
                            {starting_codons_reversed <- c(starting_codons_reversed, i+2)}
                        }

                    stop_codons <- c("TAG", "TAA", "TGA")
                    stop_codons_reversed <- c("CTA", "TTA", "TCA")
                    candidate <- data.frame()

                    for(z in seq_along(starting_codons))
                        {x <- as.numeric(starting_codons[z])
                         position <- x+3
                         while(position + 2 <= length(seq_split))
                            {if(paste(seq_split[position : (position +2)], collapse = "") %in% stop_codons)
                                {candidate <- rbind(candidate, data.frame(start = x, stop = position + 2, strand = "+"))
                                    break
                                }

                            position <- position + 3
                            }
                        }


                    for(z in seq_along(starting_codons_reversed))
                        {x <- as.numeric(starting_codons_reversed[z])
                         position <- x-3
                         while(position - 2 >= 1)
                            {if(paste(seq_split[(position - 2) : position], collapse = "") %in% stop_codons_reversed)
                                {candidate <- rbind(candidate, data.frame(start = x, stop = position - 2, strand = "-"))
                                    break
                                }
                            position <- position - 3
                            }
                        }

                    return(candidate)
}

#' Detects Shine-Dalgarno concensus sequences (GGAGG) upstream of each ORF.
#' @param candidate Data frame resulted from detect.orf()
#' @param seq_split Character vector of a single sequence.
#' @param n Window sixe upstream from the start codon.
#' @param i line of the dataframe matched for the candidate ORF examined
#' @return Dataframe with hits
#' @export
shine.dalgarno <- function(i, candidate, seq_split, n = 10) {
                    start <- candidate$start[i]
                    end <-  candidate$stop[i]
                    sd_consensus <- "GGAGG"
                    sd_consensus_reversed <- "CCTCC"
                    sd_df <- data.frame(sd_start = numeric(), sd_end = numeric(), orf_start = numeric(), orf_stop = numeric(), strand = character())

                    if(candidate$strand[i] == "+")
                        {if((start - 5) >= max(1, start - n))   
                            {for(p in max(1, start - n):(start - 5))
                                {sd <- paste(seq_split[p : (p + 4)], collapse = "")
                                if(sd == sd_consensus)
                                    {sd_df <- rbind(sd_df, data.frame(sd_start = p, sd_end = p + 4, orf_start = start, orf_end = end, strand = "+"))}
                                }
                            }
                        }
                        
                    else if(candidate$strand[i] == "-")
                        {if((start + 1) <= min(start + n - 4, length(seq_split) - 4))
                            {for(p in (start + 1) : min(start + n - 4, length(seq_split) - 4))
                                {sd <- paste(seq_split[p : (p + 4)], collapse = "")
                                if(sd == sd_consensus_reversed)
                                    {sd_df <- rbind(sd_df, data.frame(sd_start = p, sd_end = p + 4, orf_start = start, orf_end = end, strand = "-"))}
                                }
                            }
                        }
                    return(sd_df)
}
