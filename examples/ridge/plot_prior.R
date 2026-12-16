options(warn = 2)
suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(tidyr); library(patchwork)})
prof <- read.csv("results/prior-profiles.csv")
theta_c <- sqrt(2*sum(read.csv("results/prior-observations.csv")$x))
approach <- read.csv("results/prior-approach.csv")
edge <- approach$ordinary_prior[approach$distance == 0.001]
last <- tail(approach$ordinary_prior, 1)
colours <- c("Ordinary"="#b04719","Ridge corrected"="#006c72","Exact integration"="#3f5198")
lines <- c("Ordinary"="solid","Ridge corrected"="solid","Exact integration"="longdash")
d <- prof |>
  mutate(distance=theta-theta_c, Ordinary=ordinary+penalty,
         `Ridge corrected`=corrected+penalty, `Exact integration`=exact+penalty) |>
  pivot_longer(all_of(names(colours)),names_to="method",values_to="score") |>
  mutate(method=factor(method, levels=names(colours)))
ink <- "#193241"
styles <- list(scale_colour_manual(values=colours),scale_linetype_manual(values=lines),
  theme_minimal(base_size=12, base_family="sans"),
  theme(text=element_text(colour=ink), plot.title=element_text(face="bold",size=13),
        plot.subtitle=element_text(size=10.5,margin=margin(b=12)),
        panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
        panel.grid.major.y=element_line(colour="#dee7e9"),
        axis.text=element_text(colour=ink), axis.title=element_text(size=11),
        axis.title.x=element_text(margin=margin(t=8)),axis.title.y=element_text(margin=margin(r=7)),
        legend.title=element_blank(),legend.key.width=grid::unit(26,"pt"),
        plot.margin=margin(8,12,5,6)))
p1 <- ggplot(filter(d,abs(distance)>=.00099999),aes(theta,score,colour=method,linetype=method))+
  geom_vline(xintercept=theta_c,linetype=2,colour="#637888",linewidth=.55)+
  geom_line(linewidth=1)+
  annotate("text",x=theta_c*1.08,y=16.4,label=sprintf("θ = %.4f", theta_c),hjust=0,size=3.6,colour=ink)+
  annotate("point",x=theta_c+.001,y=edge,shape=21,fill=colours[1],colour="white",size=3)+
  scale_x_log10(breaks=c(.4,.6,1,2,3,5,10),labels=c("0.4","0.6","1","2","3","5","10"))+
  scale_y_continuous(breaks=seq(6,16,2))+
  labs(title="A   The range shown in Figure 8",subtitle="The plotted values stop 0.001 from the singularity.",
       x="Observation SD (θ, log scale)",y="Negative log objective") + styles
p2 <- ggplot(filter(d,distance>0,distance<=.0100001),aes(-log10(distance),score,colour=method,linetype=method))+
  geom_vline(xintercept=3,colour="#637888",linetype=2,linewidth=.55)+
  geom_line(linewidth=1)+
  annotate("point",x=3,y=edge,shape=21,fill=colours[1],colour="white",size=3)+
  annotate("text",x=3.16,y=6,label=sprintf("%.2f", edge),hjust=0,colour=colours[1],size=3.7,fontface="bold")+
  annotate("text",x=10.1,y=-0.95,label=sub("-", "−", sprintf("%.2f", last)),hjust=1,colour=colours[1],size=3.7,fontface="bold")+
  scale_x_continuous(breaks=c(2,3,4,6,8,10),labels=c("0.01","0.001", "10⁻⁴","10⁻⁶","10⁻⁸","10⁻¹⁰"))+
  scale_y_continuous(breaks=seq(-2,10,2),limits=c(-3,10))+
  labs(title="B   Moving closer from the right",subtitle="The ordinary curve keeps falling. The other two stay finite.",
       x="Distance above the critical SD (log scale)",y=NULL) + styles
fig <- (p1 + p2 + plot_layout(guides="collect",widths=c(1.12,1)) +
  plot_annotation(title="A prior on the observation SD leaves the singularity in place",
                  subtitle="All three curves use the same half-t prior on θ with 3 degrees of freedom and scale 2.5.",
                  caption="Four measurements from the RTMB example. Lower values correspond to a better apparent fit within each curve.",
                  theme=theme(plot.title=element_text(size=17,colour=ink,face="bold"),
                      plot.subtitle=element_text(size=12,colour=ink,margin=margin(b=10)),
                      plot.caption=element_text(hjust=0,size=9,colour="#516573"),
                      plot.margin=margin(14,17,12,17)))) & theme(legend.position="bottom")
ggsave("results/theta-prior.png",fig,width=11.1,height=5.7,dpi=170,device=ragg::agg_png,bg="white")
