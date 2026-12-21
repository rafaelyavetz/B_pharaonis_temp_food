# Publication figures from the fitted models and observed cups in this run.
assets <- commandArgs(TRUE)[1]
tab <- function(name) read.csv(file.path(assets,paste0(name,".csv")))
endpoint <- tab("endpoint")
foods <- c(0, 1, 2, 6)
temps <- c(15, 19, 23, 27, 31)
cols <- c("#226998", "#A74614", "#167654", "#6D4A84")
shapes <- c(16, 17, 15, 18)
types <- c("solid", "44", "13", "62")
axis_col <- "#34383A"
selected <- tab("predictions")
oxygen <- read.csv(file.path(assets,"oxygen","wet_mass","predictions_mean_95CI.csv"))
names(oxygen)[match(c("food_group","mean_rate","ci_low","ci_high"),names(oxygen))] <-
  c("food_portions_day","estimate","lower95","upper95")
fits <- c(list(oxygen=oxygen),split(selected,selected$outcome))
vars <- c(oxygen="oxygen_umol_min_g_wet", tissue="tissue_index_g_g",
          protein="protein_percent_dw", energy="energy_CN_ash_kj_g_dw")
for (d in fits) stopifnot(!anyDuplicated(d[c("temperature_c","food_portions_day")]),
                          all(d$lower95 <= d$estimate & d$estimate <= d$upper95))
# The small horizontal offsets separate cups at identical treatment temperatures.
panel <- function(key, tag, title, ylab, ticks, format_tick, left_margin = 3.95) {
  p <- fits[[key]]
  d <- endpoint[is.finite(endpoint[[vars[[key]]]]), ]
  d <- d[order(d$unit_id), ]
  y <- d[[vars[[key]]]]
  lim <- range(c(y, p$lower95, p$upper95, ticks))
  lim <- lim + c(-.035,.035) * diff(lim)
  par(mar = c(3.1, left_margin, 1.7, .35), mgp = c(2.35, .54, 0), tcl = -.23,
      col.axis = axis_col, col.lab = axis_col, family = "sans", las = 1)
  plot.new()
  plot.window(c(14.05, 31.95), lim, xaxs = "i", yaxs = "i")
  abline(h = ticks, col = "#E5E8EA", lwd = .65)
  for (i in seq_along(foods)) {
    q <- p[p$food_portions_day == foods[i], ]
    q <- q[order(q$temperature_c), ]
    polygon(c(q$temperature_c, rev(q$temperature_c)), c(q$lower95, rev(q$upper95)),
            col = adjustcolor(cols[i], alpha.f = .095), border = NA)
  }
  for (i in seq_along(foods)) {
    q <- p[p$food_portions_day == foods[i], ]
    q <- q[order(q$temperature_c), ]
    lines(q$temperature_c, q$estimate, col = cols[i], lty = types[i], lwd = 1.45)
  }
  for (i in seq_along(foods)) {
    s <- d[d$food_portions_day == foods[i], ]
    sep <- ave(seq_len(nrow(s)), s$temperature_c, FUN = function(v) seq(-.075, .075, length.out = length(v)))
    points(s$temperature_c + (i - 2.5) * .24 + sep, s[[vars[[key]]]], pch = shapes[i],
           cex = if (i == 4) .72 else .58, col = adjustcolor(cols[i], .81))
  }
  axis(1, at = temps, cex.axis = .91, col = axis_col)
  axis(2, at = ticks, labels = format_tick(ticks), cex.axis = .87, col = axis_col)
  mtext(expression("Temperature ("*degree*"C)"), side = 1, line = 1.8, cex = .94)
  mtext(ylab, side = 2, line = 2.9, las = 0, cex = .9)
  mtext(tag, side = 3, line = .44, adj = 0, cex = 1.02, font = 2)
}
makepair <- function(which) {
  layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE), heights = c(1, .117))
  par(oma = c(0, .05, .12, .15), cex = 1)
  if (which == 1) {
    panel("oxygen", "A", "Oxygen consumption",
          expression(mu*"mol "*O[2]*" "*min^{-1}*" "*g^{-1}*" wet mass"),
          c(.000,.005,.010,.015,.020,.025), function(x) formatC(x, format = "f", digits = 3),
          left_margin = 4.6)
    panel("tissue", "B", "Tissue index",
          expression("Dry tissue / shell mass (g "*g^{-1}*")"),
          seq(.02,.10,.02), function(x) formatC(x, format = "f", digits = 2))
  } else {
    panel("protein", "A", "Estimated protein", "Protein (% dry tissue mass)",
          seq(30,75,10), as.character)
    panel("energy", "B", "Estimated energy density",
          expression("Energy (kJ "*g^{-1}*" dry tissue)"), seq(8,20,4), as.character)
  }
  par(mar = rep(0,4))
  plot.new()
  plot.window(c(0,1), c(0,1), xaxs="i", yaxs="i")
  text(.35,.48,"Supplemental portions per cup per day",adj=c(1,.5),cex=1.00)
  for (i in seq_along(foods)) {
    pos <- .405 + (i-1)*.136
    segments(pos-.026,.48,pos+.026,.48,lty=types[i],col=cols[i],lwd=1.5)
    points(pos,.48,pch=shapes[i],col=cols[i],cex=.8)
    text(pos+.038,.48,foods[i],adj=c(0,.5),cex=1)
  }
}
baseline <- function() {
  means <- tab("baseline_means")
  dat <- tab("baseline_plot_data")
  cmp <- tab("Table_4")
  groups <- c("T0","cool_15_23","warm_27_31")
  group <- ifelse(dat$stage == "baseline" | dat$stage == "T0", "T0", dat$thermal_range)
  group[dat$unit_id %in% dat$unit_id[is.na(dat$temperature_c)]] <- "T0"
  stopifnot(identical(as.character(means$group), groups),
            all(as.integer(table(factor(group, levels = groups))) == means$n))
  colors <- c("#50926D","#4884AE","#BB675D")
  par(mar = c(3.3,4.65,.3,.3), mgp = c(2.7,.6,0), las=1, tcl=-.22,
      family="sans", col.lab=axis_col, col.axis=axis_col)
  plot.new()
  plot.window(c(.47,3.49),c(0,.134), xaxs="i",yaxs="i")
  yt <- seq(0,.12,.02)
  abline(h=yt,col="#E5E8EA",lwd=.6)
  for(i in seq_along(groups)){
    rect(i-.28,0,i+.28,means$estimate[i],col=adjustcolor(colors[i],.74),border=colors[i],lwd=.8)
    sub <- dat[group==groups[i],]
    sub <- sub[order(sub$unit_id),]
    off <- (((seq_len(nrow(sub))*.61803398875) %% 1) - .5)*.45
    points(i+off,sub$tissue_index_g_g,pch=21,col=adjustcolor("#273138",.68),
           bg=adjustcolor("white",.88),cex=.55,lwd=.65)
    arrows(i,means$ci95_low[i],i,means$ci95_high[i],angle=90,code=3,length=.055,lwd=1.55)
    segments(i-.09,means$estimate[i],i+.09,means$estimate[i],lwd=1.55)
  }
  axis(1,at=1:3,labels=FALSE,col=axis_col)
  mtext(c("Pre-ramp", "15\u201323 \u00b0C", "27\u201331 \u00b0C"),side=1,at=1:3,line=.55,cex=.99)
  mtext(paste0("n = ",means$n),side=1,at=1:3,line=1.9,cex=.86)
  axis(2, at=yt, labels=formatC(yt,format="f",digits=2),cex.axis=.86,col=axis_col)
  mtext(expression("Tissue index (g "*g^{-1}*")"),side=2,line=2.9,las=0,cex=.98)
  for(i in 1:2){
    h <- c(.109,.124)[i]
    segments(c(1,1,i+1),c(h-.003,h,h),c(1,i+1,i+1),c(h,h,h-.003),lwd=.9,col=axis_col)
    text((i+2)/2,h+.0015,paste0(if(cmp$p_holm_2[i]<.05) "*  " else "ns  ",
                       "p = ",formatC(cmp$p_holm_2[i],format="f",digits=3)),adj=c(.5,0),cex=.84)
  }
}
render <- function(name,width,height,draw) {
  png(file.path(assets,paste0(name,".png")),width=width,height=height,units="in",res=600,
      pointsize=9,bg="white")
  tryCatch(draw(), finally=dev.off())
  if (capabilities("cairo")) {
    cairo_pdf(file.path(assets,paste0(name,".pdf")),width=width,height=height,pointsize=9,family="sans",bg="white")
  } else {
    pdf(file.path(assets,paste0(name,".pdf")),width=width,height=height,pointsize=9,useDingbats=FALSE)
  }
  tryCatch(draw(), finally=dev.off())
}
render("Figure_1_oxygen_and_tissue",6.60,3.48,function() makepair(1))
render("Figure_2_protein_and_energy",6.60,3.48,function() makepair(2))
render("Figure_3_tissue_baseline",4.55,2.93,baseline)

# Residual diagnostics for the primary factorial fits. Each point is one endpoint cup.
diagnostics <- tab("diagnostics")
pdf(file.path(assets,"Endpoint_model_diagnostics.pdf"),width=8.4,height=9.0,useDingbats=FALSE)
par(mfrow=c(3,2), mar=c(3.5,3.7,2.2,.6), mgp=c(2.1,.7,0))
for (outcome in c("tissue","protein","energy")) {
  d <- diagnostics[diagnostics$outcome==outcome & diagnostics$model=="categorical",]
  plot(d$fitted,d$standardized_residual,xlab="Fitted value",ylab="Standardized residual",
       main=paste(outcome,"| residuals"),pch=16,cex=.6,col="#336778")
  abline(h=0,lty=2)
  qqnorm(d$standardized_residual,main=paste(outcome,"| normal Q-Q"),pch=16,cex=.6,col="#336778")
  qqline(d$standardized_residual,lty=2)
}
dev.off()
