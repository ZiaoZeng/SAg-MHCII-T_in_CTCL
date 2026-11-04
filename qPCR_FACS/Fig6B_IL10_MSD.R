## Figure 6B (Meso Scale Discovery, MSD)
## IL-10 @ 72h : bar = mean ± SEM of 4 patients, dots = individual patients
## broken y-axis (500 - 1450 squished), no extra packages needed
## in:  data/mesoscale/ (MSD export + sample sheet, see data/README.md)
## out: results/qPCR_FACS

library(readxl); library(dplyr); library(tidyr); library(ggplot2); library(scales)

OUT <- "results/qPCR_FACS"; dir.create(OUT, showWarnings=FALSE, recursive=TRUE)

msd <- read.delim("data/mesoscale/20251124_NOE_2025_prøvehold3_MSD.tsv",
                  check.names=FALSE)
smp <- read_xlsx("data/mesoscale/20251110 Mesoscale sample sheet.xlsx")

tg <- c(P15="SEA", P37="SEA", P21="TSST", P39="TSST")

d <- msd |>
  dplyr::rename(Barcode = Source_Tube_ID) |>
  dplyr::inner_join(smp[, c("Barcode","Sample")], by="Barcode") |>
  dplyr::filter(!Barcode %in% paste0("NOE_", 1221:1234),
                grepl("^IL-?\\s*10$", assay, ignore.case=TRUE)) |>
  tidyr::separate(Sample, c("Patient","Time","Trt"), sep="_") |>
  dplyr::mutate(Trt  = sub("^r", "", Trt),              # strip leading r FIRST
                Trt  = sub("^TSST-?1$", "TSST", Trt),   # then normalise TSST1 -> TSST
                conc = calc_conc_imputed * 2) |>
  dplyr::filter(Patient %in% names(tg), Time == "72h",
                Trt == "PBS" | Trt == "SEB" | Trt == tg[Patient]) |>
  dplyr::mutate(Group = factor(ifelse(Trt=="PBS", "PBS",
                                      ifelse(Trt=="SEB", "Indirect (SEB)", "Direct (SAg)")),
                               levels=c("PBS","Indirect (SEB)","Direct (SAg)")),
                Patient = factor(Patient, levels=c("P15","P37","P21","P39"))) |>
  dplyr::group_by(Patient, Group) |>
  dplyr::summarise(conc = mean(conc), .groups="drop")

m <- d |> dplyr::group_by(Group) |>
  dplyr::summarise(mean = mean(conc), se = sd(conc)/sqrt(dplyr::n()))

## sanity check: should be 12 rows (4 patients x 3 groups)
print(as.data.frame(d)); print(as.data.frame(m))
cat("rows =", nrow(d), " max =", round(max(d$conc),1), "pg/mL\n")

## ---- squish 500-1450 into a thin band ----
LO <- 500; HI <- 1450; SQ <- 0.06
sq_t <- trans_new("sq",
                  transform = function(x) ifelse(x <= LO, x,
                                                 ifelse(x >= HI, LO + (HI-LO)*SQ + (x-HI),
                                                        LO + (x-LO)*SQ)),
                  inverse   = function(y) ifelse(y <= LO, y,
                                                 ifelse(y >= LO + (HI-LO)*SQ, HI + (y - LO - (HI-LO)*SQ),
                                                        LO + (y-LO)/SQ)))

p <- ggplot(m, aes(Group, mean, fill=Group)) +
  geom_col(width=.65, colour="black") +
  geom_errorbar(aes(ymin=mean-se, ymax=mean+se), width=.15) +
  geom_point(data=d, aes(Group, conc, shape=Patient), inherit.aes=FALSE,
             position=position_jitter(width=.12, height=0),
             size=3, fill="white") +
  annotate("text", x=0.35, y=(LO+HI)/2, label="//", size=5) +
  coord_cartesian(clip="off") +
  scale_shape_manual(values=c(21,22,23,24)) +
  scale_fill_manual(values=c("grey70","#74ADD1","#D62728")) +
  scale_y_continuous(trans=sq_t, breaks=c(0,100,200,300,400,500,1500,1600),
                     expand=expansion(mult=c(0,.03))) +
  labs(title="IL-10 at 72h", x=NULL, y="IL-10 (pg/mL)", fill=NULL) +
  theme_classic(14) + theme(plot.title=element_text(hjust=.5, face="bold"))

ggsave(file.path(OUT,"IL10_72h.pdf"), p, width=6, height=6)
write.csv(d, file.path(OUT,"IL10_72h_per_patient.csv"), row.names=FALSE)
cat("done ->", OUT, "\n")
