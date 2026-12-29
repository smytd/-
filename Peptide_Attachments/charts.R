# Rebuild figure source tables and six composite figures using base R + Cairo.
if(.Platform$OS.type=="windows")invisible(suppressWarnings(Sys.setlocale("LC_CTYPE","Chinese (Simplified)_China.utf8")))
if(!file.exists("source_data/1d_density.csv") || isTRUE(getOption("atlas.refresh",FALSE)))source("panels.R",encoding="UTF-8")
draw_atlas=function(whichfig=1:6,formats=c("pdf","png")){
 dir.create("figures",showWarnings=FALSE)
 tb=function(n)read.csv(file.path("source_data",paste0(n,".csv")),check.names=FALSE)
 family=if(.Platform$OS.type=="windows")"SimSun" else Sys.getenv("CJK_FONT","Noto Serif CJK SC")
 blue="#0072B2";verm="#D55E00";green="#00826B";violet="#86529D";slate="#526175"
 ash="#ABB7C1";soft="#DFE5EA";ink="#12191E"
 # All text is black. Coordinates are given in millimetres on a 180 x 129.6 mm page.
 tx=function(x,y,t,sz=7.45,adj=.5,bold=FALSE,rot=0)text(x,y,t,col="black",font=if(bold)2 else 1,cex=sz/8,adj=c(adj,.5),srt=rot)
 ln=function(x,y,X,Y,co=ink,w=.76,lt=1)segments(x,y,X,Y,col=co,lwd=w,lty=lt,lend=2)
 headp=function(x,y,tag,title) {tx(x,y,tag,10.3,0,TRUE);tx(x+5,y,title,8.15,0,TRUE)}
 pt=function(x,y,col=blue,shape=21,size=1.15,edge="white",lw=.65)points(x,y,pch=shape,bg=col,cex=size,col=edge,lwd=lw)
 conv=function(z,r,a,b) a+(b-a)*(z-min(r))/diff(range(r))
 axes=function(l,r,b,t,xr,yr,xt,yt,xlab="",ylab="",xlabels=xt,ylabels=yt,left=9.5){
   x=function(v)conv(v,xr,l,r);y=function(v)conv(v,yr,b,t)
   ln(l,b,r,b);ln(l,b,l,t);ln(x(xt),b,x(xt),b-.93);ln(l,y(yt),l-.93,y(yt))
   tx(x(xt),b-3.05,xlabels,7.05);tx(l-1.65,y(yt),ylabels,7.05,1)
   if(nzchar(xlab))tx((l+r)/2,b-7.6,xlab,7.5)
   if(nzchar(ylab))tx(l-left,(b+t)/2,ylab,7.5,rot=90)
   list(x=x,y=y)
 }
 pal=colorRampPalette(c("#23669E","#78B9DC","#F8FAF9","#F2B56A","#C25113"))(201)
 pal2=colorRampPalette(c("#FFFFFF","#BEDEE6","#56AEC1","#187595","#14396C"))(301)
 color=function(v,b=2)pal[101+round(pmin(1,pmax(-1,v/b))*100)]
 bar=function(x,y,w,p,at,lab){
  z=seq(x,x+w,length.out=length(p)+1)
  rect(z[-length(z)],y-.95,z[-1],y+.95,col=p,border=NA)
  ln(x+w*at,y-1,x+w*at,y-1.7);tx(x+w*at,y-3.65,lab,6.85)
 }
 stars=function(x)ifelse(x<.001,"***",ifelse(x<.01,"**",ifelse(x<.05,"*","ns")))
 qval=function(x)ifelse(x<.0001,formatC(x,format="e",digits=1),sprintf("%.4f",x))
 gcol=c(blue,blue,verm,verm);gp=c(21,24,21,24)
 gl=c("CHD_Control","CHD_Treatment","HFD_Control","HFD_Treatment")
 glab=c("普通对照","普通环肽","高脂对照","高脂环肽")
 shortlab=c("CV","CP","WV","WP")
 showlegend=function(x,y,col,shape,txt,op=FALSE){
   pt(x,y,if(op)"white" else col,shape,1.16,if(op)col else "white",if(op)1.15 else .55)
   tx(x+2.7,y,txt,7.45,0)
 }
 # Sample summaries: horizontal offsets separate data symbols, without changing y.
 four=function(xoff,bot,top,v,ticks,yl,rangeY,title,letter,sm=FALSE){
   headp(xoff+1,top+6.6,letter,title)
   xx=c(1,2,3.5,4.5)
   ax=axes(xoff+13,xoff+55,bot,top,c(.4,5.1),rangeY,xx,ticks,ylab=yl,xlabels=shortlab,left=10.9)
   for(k in 1:4){
    val=v[(k*3-2):(k*3)];x=ax$x(xx[k]);y=ax$y(mean(val))
    ln(x-3.8,y,x+3.8,y,"black",1.28)
    pt(x+c(-2.35,0,2.35),ax$y(val),gcol[k],gp[k],1.18)
   }
   if(!sm){tx(xoff+c(23,45),bot-7.6,c("普通日粮","高脂日粮"),7.05)}
   invisible(ax)
 }
 for(i in whichfig)for(fmt in formats){
  fname=file.path("figures",paste0("Fig",i,".",fmt))
  if(fmt=="pdf")cairo_pdf(fname,width=180/25.4,height=129.6/25.4,family=family,pointsize=8) else
    png(fname,width=180,height=129.6,units="mm",type="cairo",res=600,family=family,pointsize=8)
  par(family=family,fg="black",mar=rep(0,4),xaxs="i",yaxs="i",xpd=NA,las=1,lend=1)
  plot.new();plot.window(c(0,180),c(0,129.6))
  if(i==1){
    # The two principal component planes are tissue-specific. No n=3 ellipses.
    D=tb("1abc_samples")
    for(j in 1:2){
      d=D[D$Tissue==c("ileum","liver")[j],];k=match(d$group,gl)
      of=(j-1)*60
      headp(1+of,126,letters[j],c("回肠表达谱","肝脏表达谱")[j])
      ax=axes(11+of,56+of,82,118,c(-39,34),c(-25,25),seq(-30,30,15),seq(-20,20,10),
             sprintf("PC1  (%.1f%%)",d$var1[1]),sprintf("PC2  (%.1f%%)",d$var2[1]))
      ln(11+of,ax$y(0),56+of,ax$y(0),ash,.65,3);ln(ax$x(0),82,ax$x(0),118,ash,.65,3)
      pt(ax$x(d$PC1),ax$y(d$PC2),gcol[k],gp[k],1.22)
    }
    headp(121,126,"c","文库深度与检出基因数")
    ax=axes(133,178,82,118,c(4.5,18.5),c(9,18.5),seq(6,18,3),seq(10,18,2),"比对读段（百万）","检出基因（千）")
    for(j in 1:2){
     d=D[D$Tissue==c("ileum","liver")[j],]
     pt(ax$x(d$aligned/1e6),ax$y(d$detected/1e3),c(green,violet)[j],c(21,23)[j],1.13)
    }
    for(k in 1:4)showlegend(12+27*(k-1),68.6,gcol[k],gp[k],glab[k])
    showlegend(139,68.6,green,21,"回肠");showlegend(160,68.6,violet,23,"肝脏")
    headp(1,60.6,"d","重分析与原始差异表的效应排序")
    tx(116,61.6,"每格基因数",7.25,1);bar(120,61.6,55,pal2,sqrt(c(0,10,50,150,300)/300),c(0,10,50,150,300))
    b=tb("1d_density")
    for(k in 1:4){
     z=b[((k-1)*625+1):(k*625),]
     l=15.9+(k-1)*42.85
     tx(l+16,53.2,c("回肠  普通日粮","回肠  高脂日粮","肝脏  普通日粮","肝脏  高脂日粮")[k],7.5)
     tx(l+16,48.7,sprintf("ρ = %.3f",z$rho[1]),7.6)
     ax=axes(l,l+32,13,45,c(0,100),c(0,100),c(0,50,100),c(0,50,100),ylab="")
     rect(ax$x(z$x0),ax$y(z$y0),ax$x(z$x0+4),ax$y(z$y0+4),col=pal2[1+round(300*sqrt(z$count/300))],border=NA)
     ln(l,13,l+32,13);ln(l,13,l,45)
    }
    tx(1.95,29,"未翻转的 GEO 原表 log2FC",6.95,rot=90)
    tx(5.45,29,"百分位（%，方向编码未核实）",6.95,rot=90)
    tx(94,3.6,"按样本标签重分析的 log2FC 百分位（环肽减载体，%）",7.5)
  }
  if(i==2){
   d=tb("2ab_volcano");h=tb("2c_intervals")
   for(k in 1:2){
    of=(k-1)*90;t=c("ileum","liver")[k];v=d[d$tissue==t,]
    headp(of+1,126,letters[k],if(k==1)"回肠  高脂日粮" else "肝脏  高脂日粮")
    ax=axes(of+12,of+87,81.5,119,c(-5,5),c(0,3.08),-2:2*2,0:3,"环肽减载体（log2 倍数变化）","-log10 (q)")
    xx=ax$x(v$logFC);yy=ax$y(-log10(v$adj.P.Val));hit=v$adj.P.Val<.05;up=v$logFC>0
    points(xx[!hit],yy[!hit],pch=16,col="#8497A538",cex=.35)
    ln(of+12,ax$y(-log10(.05)),of+87,ax$y(-log10(.05)),slate,.8,2)
    ln(ax$x(0),81.5,ax$x(0),119,ash,.7,3)
    pt(xx[hit],yy[hit],ifelse(up[hit],verm,blue),ifelse(up[hit],24,25),1.00,"white",.36)
    showlegend(of+15,122,blue,25,paste("下调",sum(hit&!up)))
    showlegend(of+69,122,verm,24,paste("上调",sum(hit&up)))
    tx(of+86,ax$y(-log10(.05))+2.2,"q = 0.05",6.8,1)
    label=function(g,dx,dy,side){
      ix=match(g,v$gene);x=xx[ix];y=yy[ix]
      ln(x,y,x+dx,y+dy,slate,.55)
      pt(x,y,if(up[ix])verm else blue,if(up[ix])24 else 25,1.0,"white",.36)
      tx(x+dx+ifelse(side==0,1,-1),y+dy,g,6.95,side)
    }
    if(k==1){label("Hoxb4",-6.3,9,1);label("Slc17a4",-4.6,14.3,1);label("Crebrf",4.5,10.2,0)
       label("Entpd7",7.2,5.2,0);label("Aldh4a1",9,12.2,0)}
    if(k==2){label("Ehhadh",7,1.8,0);label("Socs3",-6,2.45,1);label("Mt2",-3,4.4,1);label("Acaa1b",11,-2.8,0)}
   }
   headp(1,67,"c","关键基因的环肽效应")
   tx(177.5,67,"点为模型估计，横线为 95% 置信区间",7.3,1)
   g=c("Nr1h4","Fgf15","Slc10a2","Cyp7a1","Ehhadh","Pex11a","Acaa1a","Ppara")
   y=53.7-(0:7)*5.75-ifelse(1:8>3,1.5,0)
   tx(5,60,"组织",7.3);tx(19,60,"基因",7.3);tx(5,y[c(1,4)],c("回肠","肝脏"),7.35);tx(25,y,g,7.65,1)
   ln(1,mean(y[3:4]),178,mean(y[3:4]),soft,.65)
   for(k in 1:2){
    xx=29+76*(k-1);v=h[h$contrast==c("CHD","WD")[k],];v=v[match(g,v$gene),]
    X=function(z)conv(z,c(-3.5,2.5),xx,xx+42)
    tx(xx+21,60,c("普通日粮","高脂日粮")[k],7.7,.5,TRUE)
    tx(c(xx+48,xx+61),60,c("效应","q 值"),7.25)
    ln(X(0),8.8,X(0),57,ash,.8,2)
    ln(X(v$CI.L),y,X(v$CI.R),y,c(blue,verm)[k],1.45)
    pt(X(v$logFC),y,c(blue,verm)[k],c(21,24)[k],1.12)
    tx(xx+48,y,sprintf("%+.2f",v$logFC),7.1)
    tx(xx+61,y,qval(v$adj.P.Val),7.1)
    tx(xx+70,y,ifelse(v$adj.P.Val<.05,stars(v$adj.P.Val),""),7.6,.5,TRUE)
    ln(xx,8.8,xx+42,8.8);ln(X(-3:2),8.8,X(-3:2),7.9);tx(X(-3:2),5.9,-3:2,7)
    tx(xx+21,1.95,"log2 倍数变化",7.25)
   }
  }
  if(i==3){
    zz=tb("3a_Z");v=tb("3ac_logCPM");d=tb("3b_effects")
    stopifnot(identical(zz$gene,d$gene),identical(zz$gene,v$gene))
    headp(1,126,"a","每个肝脏文库的相对表达")
    headp(92,126,"b","不同干预下的肝脏表达差")
    X=18+(0:11)*5.78+rep(0:3,each=3)*1.1
    Y=111.8-(0:15)*3.83-c(rep(0,6),rep(1.25,4),rep(2.5,6))
    U=99+12.45*(0:5)+rep(0:2,each=2)*1.65
    ee=as.matrix(d[,c("CHD","WD","Feno","liverKO","FGF15","FGF19")])
    for(k in 1:4){
      xx=X[3*k-2:0];ln(min(xx)-2.83,119.3,max(xx)+2.83,119.3,gcol[k],2.3)
      tx(mean(xx),121.7,glab[k],7.1)
    }
    tx(X,116.5,names(zz)[-1],6.9)
    for(k in 1:3){
     xx=U[c(2*k-1,2*k)];ln(min(xx)-6.1,119.3,max(xx)+6.1,119.3,c(green,violet,slate)[k],2.3)
     tx(mean(xx),121.7,c("环肽减载体","非诺贝特减载体","激素减载体")[k],7.2)
    }
    tx(U,116.5,c("普通","高脂","LWT","LKO","FGF15","FGF19"),7.1)
    for(k in seq_along(Y)){
     y=Y[k];tx(13.5,y,d$gene[k],7.4,1)
     rect(X-2.86,y-1.87,X+2.86,y+1.87,col=color(as.numeric(zz[k,-1]),2),border=NA)
     cell=ee[k,];tint=col2rgb(color(cell,3))
     tint=rgb((tint[1,]*.68+255*.32)/255,(tint[2,]*.68+255*.32)/255,(tint[3,]*.68+255*.32)/255)
     rect(U-6.17,y-1.87,U+6.17,y+1.87,col=tint,border=NA)
     tx(U,y,sprintf("%.2f",ifelse(abs(cell)<.005,0,cell)),7.15)
    }
    tx(30,46.9,"行 Z 分数",7.15,1);bar(34,46.9,45,pal,c(0,.5,1),c("-2","0","+2"))
    tint=col2rgb(pal);blend=rgb((tint[1,]*.68+255*.32)/255,(tint[2,]*.68+255*.32)/255,(tint[3,]*.68+255*.32)/255)
    tx(118,46.9,"组内处理效应",7.15,1);bar(122,46.9,45,blend,c(0,.5,1),c("-3","0","+3"))
    for(k in 1:3){
      g=c("Ehhadh","Pex11a","Ppara")[k]
      yl=list(seq(7.5,10,.5),seq(3,5,.5),seq(6,7,.25))[[k]]
      z=as.numeric(v[v$gene==g,-1])
      four((k-1)*60,10.4,32.7,z,yl,"logCPM",range(yl)+c(-.05,.05),g,letters[k+2])
    }
   }
   if(i==4){
    dd=tb("4ab_samples");h=tb("4abc_interaction");f=tb("4de_hormone");ff=tb("4f_checks")
    for(k in 1:2){
     of=(k-1)*56
     g=c("Ehhadh","Pex11a")[k]
     headp(of+1,126,letters[k],paste(g,"非诺贝特响应"))
     yt=if(k==1)12:18 else 13:18
     ax=axes(of+11,of+53,82,116,c(.43,2.57),range(yt)+c(-.25,.25),1:2,yt,ylab="芯片表达值",xlabels=c("载体","非诺贝特"))
     for(j in 1:2){
      gen=c("LWT","LKO")[j];z=dd[dd$genotype==gen,]
      co=c(green,violet)[j];sym=c(21,23)[j]
      m=sapply(c("vehicle","Fenofibrate"),function(dr)mean(z[[g]][z$drug==dr]))
      Y=ax$y(m);ln(ax$x(1),Y[1],ax$x(2),Y[2],co,1.12,c(1,2)[j])
      for(l in 1:2){
        v=z[[g]][z$drug==c("vehicle","Fenofibrate")[l]]
        x=ax$x(l);pt(x+seq(-4.4,4.4,length.out=length(v)),ax$y(v),co,sym,1.1)
        ln(x-5.2,ax$y(mean(v)),x+5.2,ax$y(mean(v)),"black",1)
      }
     }
     u=h[h$gene==g,]
     tx(of+31,73.5,sprintf("响应差  %+.2f    q = %s",u$dep,qval(u$depQ)),7.3)
    }
    headp(113,126,"c","两种基因型的药物效应")
    v=h[match(c("Ehhadh","Acot1","Acaa1b","Pex11a","Acaa1a","Acox1","Ppara"),h$gene),]
    X=function(x)conv(x,c(-.4,3.6),129,163)
    y=114-4.9*(0:6);tx(127,y,v$gene,7,1)
    ln(X(0),81,X(0),117,ash,.7,2);tx(172,120,"交互 q",7.2)
    ln(X(v$wt),y,X(v$ko),y,ash,1.3)
    pt(X(v$wt),y+.32,green,21,1.08);pt(X(v$ko),y-.32,violet,23,1.08)
    tx(172,y,qval(v$depQ),7.05)
    ln(129,81,163,81);ln(X(0:3),81,X(0:3),80);tx(X(0:3),78,0:3,7);tx(146,73.6,"非诺贝特减载体",7.25)
    showlegend(14,66.8,green,21,"LWT  肝细胞对照");showlegend(57,66.8,violet,23,"LKO  肝细胞 Ppara 缺失")
    tx(140,66.8,"GSE73298  每种基因型载体 4 份，给药 5 份",7.1)
    for(k in 1:2){
      of=(k-1)*56;g=c("Cyp7a1","Nr0b2")[k];r=f[f$gene==g,];z=as.numeric(r[1,2:7])
      headp(of+1,57.6,letters[k+3],paste(g,"激素响应"))
      yt=if(k==1)seq(4,12,2) else seq(6.5,8.5,.5)
      ax=axes(of+11,of+53,17.8,50,c(.5,3.5),range(yt),1:3,yt,ylab="log2 (信号 + 1)",xlabels=c("载体","FGF15","FGF19"))
      for(j in 1:3){
       v=z[(2*j-1):(2*j)];x=ax$x(j);ln(x-4.2,ax$y(mean(v)),x+4.2,ax$y(mean(v)),"black",1.2)
       pt(x+c(-2.4,2.4),ax$y(v),c(slate,blue,verm)[j],c(21,24,23)[j],1.23)
      }
      tx(of+31,8.7,"相对载体的平均差",7.25)
      tx(of+31,3.6,sprintf("FGF15 %+.2f    FGF19 %+.2f",r$FGF15,r$FGF19),7.3)
    }
    headp(113,57.6,"f","FGF19 基因集的跨研究复核")
    h0=ff[ff$source=="FGF",]
    tx(c(144,167),49.5,c("FGF15","FGF19"),7.4)
    for(j in 1:2){
      sn=c("F_up","F_down")[j];vv=h0[h0$set==sn,];y=42-13.5*(j-1)
      tx(130,y+1.5,c("F 诱导","F 抑制")[j],7.4,1);tx(130,y-3.1,sprintf("%d 个基因",vv$n[1]),6.95,1)
      for(k in 1:2){
       x=c(144,167)[k]
       sz=.83+sqrt(-log10(vv$q[k]))*1.2
       pt(x,y+1.45,if(vv$q[k]<.05)verm else ash,21,sz)
       tx(x,y-3.3,qval(vv$q[k]),7.4)
      }
    }
    tx(146,17.8,"圆点越大，q 值越小",7.15)
    tx(146,13.1,"橙色表示 q < 0.05",7.15)
    tx(146,7.6,"d 至 f 每组 2 个阵列",7.15)
    tx(146,3.2,"生物学独立性未确认",7.15)
   }
   if(i==5){
    d=tb("5ab_ranks"); C=tb("5c_camera")
    sns=c("P_up","P_down","F_up","F_down");labels=c("P 诱导","P 抑制","F 诱导","F 抑制")
    co=c(blue,blue,verm,verm);lt=c(1,2,1,2)
    for(j in 1:2){
     of=90*(j-1);ct=c("CHD","WD")[j]
     headp(of+1,126,letters[j],c("普通日粮下的基因排序","高脂日粮下的基因排序")[j])
     ax=axes(of+13,of+87,77,119,c(0,100),c(0,100),0:4*25,0:4*25,"调节 t 统计量的百分位（%）","累计基因比例（%）",left=10.8)
     ln(ax$x(0),ax$y(0),ax$x(100),ax$y(100),slate,.9,3)
     for(k in c(4,2,3,1)){
      u=sort(d$rank_pct[d$contrast==ct&d$set==sns[k]])
      lines(ax$x(c(0,u,100)),ax$y(c(0,100*seq_along(u)/length(u),100)),type="s",col=co[k],lty=lt[k],lwd=1.42)
     }
    }
    for(k in 1:4){xx=13+37.5*(k-1)
      ln(xx,63.5,xx+8,63.5,co[k],1.6,lt[k])
      tx(xx+10,63.5,paste0(labels[k],"  n = ",sum(d$set==sns[k]&d$contrast=="WD")),7.45,0)}
    headp(1,55.3,"c","基因集对相关性设定的敏感性")
    showlegend(87,55.3,green,24,"相对上调");showlegend(110,55.3,violet,25,"相对下调")
    tx(176,55.3,"灰色表示 q 不小于 0.05",7.1,1)
    yy=34.2-7.95*(0:3)
    tx(14.3,yy,labels,7.4,1)
    for(j in 1:3){
      x=18.8+(j-1)*54
      tx(x+24,48.7,c("普通日粮","高脂日粮","日粮与环肽交互")[j],7.9,.5,TRUE)
      ln(x-1.9,45.7,x+49,45.7,ink,.7)
      for(m in 1:3){
       xx=x+(m-1)*17.5
       tx(xx+5.4,42.1,c("固定 0.01","固定 0.05","估计相关")[m],7.1)
       for(k in 1:4){
        v=C[C$contrast==c("CHD","WD","DxP")[j]&C$set==sns[k]&C$rule==c("main","rho05","estimate")[m],]
        up=v$dir=="Up"
        pt(xx,yy[k],if(v$q>=.05)ash else if(up)green else violet,if(up)24 else 25,1.07)
        tx(xx+2.1,yy[k],qval(v$q),6.95,0)
       }
      }
    }
    tx(90,2.95,"每种设定对四个基因集的三个对比统一校正，图中数字为 q 值。",7.3)
   }
   if(i==6){
    d=tb("6ab_scores");s=tb("6ad_differences");po=tb("6c_permutation")
    for(k in 1:2){
     sn=c("P_up","F_up")[k];of=58*(k-1)
     v=d[[sn]][match(paste0(rep(shortlab,each=3),rep(1:3,4)),d$short)]
     yt=if(k==1)seq(-.4,.4,.2) else seq(-.5,.75,.25)
     ax=four(of,85,119.4,v,yt,"基因集评分",range(yt)+c(-.06,.06),c("P 诱导集","F 诱导集")[k],letters[k],TRUE)
     ss=s[s$set==sn,]
     tx(of+c(23,45),77,sprintf("差 %+.3f",ss$Difference),7.2)
     tx(of+c(23,45),72.4,sprintf("P = %.2f",ss$permP),7.05)
    }
    headp(118,126,"c","高脂日粮 P 诱导集的置换分布")
    ax=axes(130,178,85,119.4,c(.3,20.7),c(-.45,.45),c(1,5,10,15,20),seq(-.4,.4,.2),"分组按评分差从小到大排列","评分差")
    ln(130,ax$y(0),178,ax$y(0),slate,.68)
    ln(130,ax$y(po$diff[po$tail]),178,ax$y(po$diff[po$tail]),ash,.7,2)
    ln(ax$x(1:20),ax$y(0),ax$x(1:20),ax$y(po$diff),ifelse(po$tail,verm,ash),1.1)
    pt(ax$x(1:20),ax$y(po$diff),ifelse(po$tail,verm,slate),ifelse(po$observed,24,21),1.09)
    tx(154,72.4,"双侧 P = 2 / 20 = 0.10",7.35)
    for(k in 1:4)showlegend(9+30*(k-1),65.5,gcol[k],gp[k],paste(shortlab[k],glab[k]))
    showlegend(135,65.5,verm,24,"实际分组")
    headp(1,57.7,"d","逐个去除样本后的评分差")
    headp(91,57.7,"e","高脂日粮 Ehhadh 模型复核")
    dr=tb("6d_omit"); q=tb("6e_refit")
    X=function(v)conv(v,c(-.42,.5),25,86)
    ln(X(0),11,X(0),51,ash,.8,2)
    yy=46-9.8*(0:3)
    tx(23,yy,c("普通 P 诱导","普通 F 诱导","高脂 P 诱导","高脂 F 诱导"),7.45,1)
    for(k in 1:4){
      v=dr[dr$diet==if(k<=2)"CHD" else "WD",];v=v[v$set==if(k%%2)"P_up" else "F_up",]
      y=yy[k];xx=X(v$delta)
      ln(min(xx),y,max(xx),y,slate,1)
      ln(X(v$full[1]),y-3.4,X(v$full[1]),y+3.4,"black",1.2)
      pt(xx,y+c(-2.5,-1.6,-.65,.65,1.6,2.5),if(k<=2)blue else verm,rep(c(21,24),each=3),.95)
    }
    ln(25,11,86,11);ln(X((-2:2)/5),11,X((-2:2)/5),10);tx(X((-2:2)/5),7.7,(-2:2)/5,7.15)
    tx(55,3.3,"环肽减载体（评分差）",7.4)
    XX=function(v)conv(v,c(.8,2.3),114,164)
    YY=49.8-4.85*(0:7)
    tx(112,YY,c("全部文库",paste("去掉",q$run[2:7]),"上四分位"),7.1,1)
    tx(172,53,"效应",7);tx(172,YY,sprintf("%+.2f",q$logFC),7.05)
    ln(XX(q$logFC[1]),11,XX(q$logFC[1]),51.8,slate,.75,2)
    color0=c(slate,rep(blue,3),rep(verm,3),green)
    ln(XX(q$CI.L),YY,XX(q$CI.R),YY,color0,1.15)
    pt(XX(q$logFC),YY,color0,c(23,21,21,21,24,24,24,23),1.1)
    ln(114,11,164,11)
    tck=seq(1,2.2,.3);ln(XX(tck),11,XX(tck),10)
    tx(XX(tck),7.7,tck,7.05);tx(139,3.3,"log2 倍数变化及 95% 置信区间",7.35)
   }
   dev.off()
 }
}
draw_atlas(getOption("atlas.fig",1:6),getOption("atlas.format",c("png")))
