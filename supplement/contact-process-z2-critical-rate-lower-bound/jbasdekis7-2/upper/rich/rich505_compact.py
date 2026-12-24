def verify_upper(p=101, q=200):
    """Check the square-lattice bound for rate p/q per occupied neighbor.

    A little-endian bit mask marks the nonzero terms among 8593 integers.
    For these terms the eight byte planes of 2*abs(x)-(x<0) follow, low first.
    Its order is r[5], K[5,5,3], Ktail[3], Y[5,5,3], Ytail[3],
    C,F[6,6,u,u], R,S[5,5,u,u], bias[terms,6,6,3,6,2]. All arrays are row-major.
    R,S replace C,F at tag one. At tag two use 2R-C and 2S-F.
    """
    from base64 import b85decode
    from fractions import Fraction
    from itertools import product
    from lzma import decompress

    def check(ok, label):
        if not ok:
            raise ValueError(label)

    check(type(p) is type(q) is int and min(p,q)>0, 'rate')
    table = (
        b'000010RR90|NsC0{{Roc@;^AY{%`W0%$8WUz-9CCr39Y;3sl81ntrGgo13VGp1)+$BIZ<6LdhI(to0PnGw1sR_>Hil=pjN>7Ty~(+PPeeg+X)8+4tt{%v7h_2c}R}IhE>Dj~eO@LUwyY^zT(6(s6V!nd-YLk9r!j6twa%TTKJ1Os&>&Z08N~J{dhGYuBqdCJR2R^E-P4gA(&6#w)pUXIl#?HE#Pe3+5s?I0=i->%zyPEEsZVdK&#Tv3uoQYx+?`)$8j%6ALlJ3hl(lFvJLbLan4L?-B{bLoP>P#p|w6k*uBZZErI|1|vWT`m(ykn8qSdFjI&6cbe?)-$oDZPe90Puw-Pi*7VjZ27ZED3GX!2Ae>(^sQDgj5CI!+z!@3<7A+xP;WwV}Vhu$Vcub%u6m7{)=$WW)$EPr=cu#$LY5dj2v(x;D$l-zQ`PARDqB)wVn%OtjKS@!HnD_)A+%1mAp&F&{2M)KFh_!}^chjxyn-UVypR$&}u{}k9>&Hb(;j#lO5tMkVbjPgH8)03^bWP%UHkX=%lr_+?+|FR}7&w~5q!jIZsAW#HmO>-@zAn)~4BmbhX(819`)-8a%FEZ>-*veC+=oWQK1jVj{+k{ad40005e=Yd|1FY{t1sQ=hUD=Wx5;vC*kdr5ziqDDbU1gt&cib~G1O`C;yiDN_r_Qy>MhjDJ5bba?Q9+uHUo6#Rd-G;9}Xt*w36`P?wR5xhQW!?-6VH=A-9VqR|yAKq0go0p-$s2mC%<w=@`c1w0G?LchGp$)Kk@X>g|QF<*>5S<`)zC@GDr^Y=b5SliH1d(AYMbhEn`Ea6ns4BEo)4XEMdV(&O`59G7&vhv%c#yMKp(ev$Ad8KQ)JeNvRVN9qW#3{!V(H*$ox?Kh=ATa=N9|HZ#~fn#|d*D-9V+lnb+&_=r*a5jkcykTnwLl<{{0#e`2p5@bf3qIDm4sY%nsH2UQIN(B&8zrue'
        b'4j!&#(O_;Pd;rXzWUPRKwSqfevFmeaw+?ls?Xj_3uQT$eLDl3Vp8vqRyW8c3kL~OuGhl)A7WNPZ#WEXr^DXUAs8=QY@k1Z-jg+qTwGZPrT`0<u8S+)U+yt66Lk+fQYZ*mc^*-F3AEla|)TPPB-0R$UJqT18ZIfo>Uws8(fj?%9L+we}*~UUnq(W6oNgdT_2xi4Axc)_G+Oz5y!|ViEOlrcUqab6LzF-T=-iUz0NwekL6wWPaI7e`cbzIKJ)5kT+-c3Esum2)+&41jf$r#IEv+2-I=7oExV1+V#N~3M3`9~PxJ{=P|bQU*}3vXbMHMGsps?I5ZO7@I=5yr4+JqSGSMY-xRnbL3N?tnElRq(%u`a$?u(g6ra%X{O|stmD63e&y3*~!L>Ib@{G=J=2rLB}d?DC7IEPX6r?)50LCN<^ICr{>H^q^pewyU6V462~=F2`L%QxzlJ=5K)D_h7Bq29eGMCTo@#5BK2K|rJ^#+F1kCYYpGR+F_-N^1oiMf&KzhW&fo2(|4)x7Tw%Bevsyc-Y?dUzGQbw5KH7L{%Lq(^$=#%n@v&|ki4L(Eb-crwnIA)=^qZ-Z)y9uk!*K{tUVvj~Bvgd7%@6(C;|Ph(CMDZa()(g34!2t(Xz@wg@Gt@~-0)vK)X)4c(7J_;+xt(*<4KxHitl!UY=c>)BT8a@oZ^4{P~k|EBa^jO0tYq87N+W((LtbKo6t(|UKjY)^P9J4Mo^9}h?#Z2I8-bYr;{GWIxMqYERV<$0>_uB)JG{j)o2dWhOqeYOXpLlyS-1$WV)KJS#o#>DIG{@TtyFxS>#p}U4)(pru_an?9Fhj`NaCLm8$ngMEZ43O&f6wpgDZQH;_a2O>QXqE{1%^#b$&Me*|AZXR#iWj8QKW^Ck0gODCr4XbGlxh<TzH&b8Fu%Befn50v}ck$=lRKGg+8h@4IGxM|{n=Rx4um!G8H%QqZCD)VZ(^HO?1'
        b'dE0obU@^o*JTUUA1VXa>ek!W3I1(GGg|%dreWIONWIHaW8<KvM2rJ&c8PCxhi*e#Nz&7I65Q~fWA1#JMjQC<hyJ$7x`9u>Jtgl)EiH(_BO5PCDKu+s>^zw|`_f+z36zZO<n-g#RX|NrrZPdGK9KLuklM0eLm&E(kt$Uz%K<^`FM%31>bKAhqNHkB{@HR@krAE|z(~T;E;Ivq8gr6zmmFnM4&S}}dk}K?RTs~AiBLX2F$0Ea3<~*;fBpAL0w7mmo_>{}_j(ZH5eRu4#01v-S>Dp`!u}L!dB{{3%94DgE(ymD&m>3x)$5>9dPI6rt*TAAXan{j>7YGK3X-po2*PJNjjqV0NAUPcx+VPq92rQNm5b_dl46b@NB|JT84C3!w?3f3XPTk+A-@^A31cDJg9HH7-*)^y;9GSb^AkIH(%uG~sI+NQ**)8pA?4PQSQop8%+%5{Nsww6~0T!JV!;7T0uFWmN#tovn`YmJ?l2D-%&<c}RJJUih6|Tb;(F=IHSB7?EPH!3S*0w;<sG%9E;ItlF^*4X0wt>8ev{jBCT{HDO(!&}b(-OtyHsHGC>X;>Im10oJQzr$w0mQN0a{)pIRphv<;Q)h{Q3tbr3QaPi^q3Plegs^Ah&OvAgg8C+Aj%dR$4bx%#Ui(u;2bML8CK0!@IW^a#AX&G(g?R767=z1sq0e$9vM>8$ES;}aoLEvVP>!TDY=9<%6u^U5eZfLwloA^s(D8;kR*hW#{NGbMCxV=R#RI9_r*Dry_-9X;oii_;#V6bH%&m=y?Oi6&w3&b%);t=fFb=!P&E`cIkgcJN@jIsNC(Z`ykc2=lyRrcadvM_Mb*zaOf4Qq+5?O>p@6dXIM*MGqZ}Om`)wNPB`_BHwqLNl+N*Vrc2WF(YbbW<yLF(DBr>Cml(DfkC@JFx`PXgtZ}K8ZZl5B!w9o!(J+J?D&*7YyIgav_S|t;yd{71#djQ>RAv!<N'
        b'wYu>h`-E16xvs?l$sJp<LPrhIvgg*r{aZE8P|9&xuWZio3C_H0mpQWY-z<~|Q9pzF#t-z@G~XTqgx~(_manfnahse_dIkKK@P)a6ms7-S9QWt}xH?EDsY_IrRA$~QbqE<*dYP_&MVoqTw6x%ip()$7Q#V%ZHe|J5=dCxv>=o0SR?{H3hiO>{93%P^kMDNY{R@v{pCL^3EMlbqbRZmrc|Ll3e4bW`zN$ZP{BdVoQs^hw_hkShN+?0p#a77kIA44mVgy;ktN3EQMZ+%00lS8^e(GflkkTf`6PNk5a6!pw<KaC>D!V0Ic|c?*W3rW4f_37%2Y%uI>zpcLo#TlCDr?S@$&~j-A$R{fRYfaV(vz$yG|LRx7mO#9Y`EG`I7zO3BVCudekf4@A(V=rZqL^7hobeTQlIXTiPjHJIh={JDHJwaOl4M3b=T<yUW90%V9p}1C<qB=U|+BfkC|m_r$RAs9|~;IsEb)0lQg}pIx0d98$j{PHS}PwIrpFhUtdva(^x!DOSR;b`m`uvcBzgdDji6+H~csz3>0Pj#n&Bvt-k&7mJMqU#W7YzzGrdL%*>L!kD>{bPiwP4WR+XA{~UnM@ZQHM5|e1dM9U5Di-q-{uI&E}hq6H9%;#$7`pL&St)~yBvJcRxp!rD^H^S8w^8X8zAV6GUx2&HO62$!NF+~h#bzqVWJdCIfXI5(nt(++AO`<d*iot0d?GWn~Y2-Tq-?#)%v|N6|CBfhiFl%sJPUz!emDR{uxV@K~$)a!QLxu1+Ydogbq&dWD|3PHTG^0&{3ZvR}Y;qx&Qcv=bm+Z2gpJXN?tX2aIRIwm6e8v*;a|+H`8oomqIlGPrj#-i}Kt+1|#44&I304aLdl#U_IO6p?9KS1JN>ZfZrXFMa(P3-eKdsxmtjUdKVL&b|Q94qSMh%!&qXHYC0!bE#ADs&lXyrZ4$|<l#nqX1O*g8<=J}At2BQ(4sIoC<X'
        b'DM9BfDT<AP*iN@%;DRtE7sud91bx+3wq0snBh`Wn^mpnnQzXXR|0f)Rg%%Ur-gPV}C_`wFpnOM~nm{2&S>bVnGE$S7p%hlMXXy@FJ#nd;Pj0vp;1cZAk!nGN0&<(Jz@iIUOIvsDLKq$T^N9=>2(eR^R}=J8AxqOA^G>cLvOJ@GtIM`JC%c+wJua1WUd6&r+w^_7mR!=;KT05_loUnun7sm^^zc1?ZUbSMmuc+-!nIC@)l^U+yY;HFWpNl<ZGaeA{dVr48C=W2p~j#tR0e7+99~R8>c1Ac@D9AOk2!@32<Dmpu;xzn=fBg)@AS>IEB7uIW|Lsd8S-#jz!5OL>1tMqu($pfTNnADld<T#!PO!a5Pn4&XUq4<6_r_f!_7Z(L5`kZPYy<<OXPkgiyy%pSss5L42^z&k(JDcr7L~3%xPlpW}Q4)bgu`ZzYdebSvVn0GRnt7sF3YVyt|DYDw~I;TBs|<wlY@>%m3{Ok)4$kAp!Uf$*Cm;=VGKUQ-og~@8Y+?aFf0(`xmP0U89pP%;c5njlH|=?(_&u{C(^M+~>L372m@t&x#>e&(v*D|AV~UB8#DbaAH{qcLw)c5TD_@(R-!jN#Jsj2^&m6@ubAXT>@_$R%341e^X-&nGE`eh<jQqUafUrxb)SZ;Af-lY_>@Ick)fX<)!)*N?AlD9fP9m0bx`naVqbC4wwye0fOOzSt=9_kqSTr%9-x%-O48mlEwz~mprx5{Jx6qz5wCS{*%9cvXBtU2Ooqg9%5^s^P+_^;|HEv8A(51k#w1S&L3yPV>#bj9uq(uJurUH3xocFIf(WsRc;`AfVL|?f>^i=<E?MI2cP#S)LvXm?P@iB%Xa3HOf6>R9xle&Oz{0EZL~iaL~a@Ul!Y?1WdJiKarPT$Bj0g}t3i<ebrC&W1k;lJB$Vfuh}o06J0eWFUqxeiZwh|7Fbl>$QIl@_WDUBvGIW&u&KS~z*CqH7'
        b'(3v9Q?5l`13u;W2*xibGf#egwH9yAYU{DLrQ8OVt33cVa*0e6>8@0tS?QN*A_-%vVhhwa+fJRsFCSd>r{a&_mV4>grs!uxtUJ_-dxAgqPdp$#<b18$w4p%4C|DH8lUBL=mnLCG2*i3No8DA9;pUA#jZw21@-R>4AjqbPppEnRG;8P9{*3WFS->juif~VX43fk`HUHRhEz>DvvhY3V>!VZ^L8`M;S5>MXP9ih4^M4=N=bVYSU4NDr@g#>mQHS7hHH-c2H_Y_chJZg<EXisZ@m_A@$iu-Qx)E;q*OS*kV^6GJAU%ms}8YkFK;G8{E#3`fPM*Ja>5bB1X6K#q=D^cyFL%a2|M$b3847QlFmh^JQKx>GhyPM}5WABt_cw&{>V-=Nsbl4;U210+OHVl{U;S#-XO7UL}WHLEEdZc8t5M#&8JixBgzp;~#ANByA;)4u5zXFiwb77?^jbA3<&gqJi3hbPQIKPdZgqb(RPq#QweUOj#`L?@&`LD_W>#htk&iyXhEen#Ic&D(WzkeQo%x&?K$)nJGB?0l}{;RO6`3izVQ*NX==PuEhbwO9_vwe>i!`g>;2%{LlN$iKbtg^e87i-!AR)GT>by4wn;87257Q$nEtsf}AreQ;+?h3fq=Xh4ha{Fq0h23rZmstp)$sE>rWXVN7w&=$P2j3Ugw&Hsdx_J(!drSUhT$}Ez7WwQ283bqXYR_|(6@+Po4OLXt<64;{7%Z5sGa}O+oq)$W;qjD)==R_%qebEpg22<N$YvtG{V9G7PKP{E0G_k8{%YV4#L)pzKO^a4#8&+;J$&re@vg1uAzQs$n+56dpb6*W4|LD$VSFd8)lP!kU?YNKY6jzI+T1ght|73D;)z~Cw<d)<Yw=6wlrNGIQJq=mz6t2%MM;IsS6}*c82WPhel`z^dv2-A+xg5#MB`UQASb&<80L7ny5KnlnKC$u5m>w$yDes$X1&~dfuN4I'
        b'7DAAf=EK7m$+P9Fh3{&uUX!jFtMdBM^!}`O)T~2Do<O}U{a8Iq@NXzb$bKtJ0Yx_yC7sA|(ZK_q>nN5cGSfS!a^43ku&Mp@z$Z}WQ0<22UT*Sq366jt%Z^b|MyNio4c9YMae#T%8eMx=W;7ll(f!9`>kac?kM?SZE=q~MpJM?Cl4VFb84n;jnZg5SpDLUuJYVo(+Zb&}=wz0k))Nlj(t-K^TOWG!716bE9+GdV^zn(@V9mA#G>@Qed4=JTqq}0=`jeO(bPff0qV%^d;7&Ca*z39(u>aKVvk1f|4bzsDw+|7n$@9ir_LGaLV}@Vf-u<r-f5^9;*I$%z9|Jb-DbpFGcD%M*i-;B9Q!HH8RH68kCt7shNPC+1Qdx#e@TYefW+0w@+`F?va*1H@UnOP527od`EG0fbDF@4j-|pAVV}K>xuH6a%=_uo}!AS7bf_-w*GWfo)nNk-(|IZr6V}nKG{${^ESANYm<KEE&`HNCVgGV|-)^KI&Q-t+tn73Hj+}SnU{H7K%2j;?zih6T@mTKqe$Dk^~)Zrfuq?$rNsQW~(ckF+rnkf6}LWY229CHTXj9){5(=Pllw}u@IB8kdpxf{;%bW+UA0U{YW2G0|Zsi;G7!om2r%nF*h<iz58-oyZVE1@tDx;XRYkW11;IQyFZ0<oPY*wE+0?E<Q5y6d8&&1LmzcP$yc2qd9Ku3kj27zx}xrKXHqY44lQqQIT~a^!$Fm!<a?v+v@wN9BX`h~u10_ZRnERi7bPk4{ScAxyZY9O%ed42kn!VQZ&G8~m;mo|_dYSV6}UciWEh>jsT_fEq$X5ww%ahiR44`DNphx0abDS!qte)p?}`3HR{tRFOgHdHUSc^G|>IO}@CZvFoH%>o-Rac*-9zSdR~A!Ozgh)qAQVYC3~<+mlA1k6!~Gx3wIo>45QS)LQ$O{qI#l=*6FfgUec)y!jfrSAG9xUqyS8FHGlLv|erz'
        b'Q$O9?8l*P&@?^tXhbWMwm9kiq&TgQR{>PMDTIalli|1Lu?}`w%Qz1GFr!y_RY9MuxiZJW9a&=`qyVSfHn1x@y75qImx~+Y7`x!xIOj(pDamYNqd3cxQubdh=y5%yTt!PB(ouaV%%m1gVVpXAcCzGh=8-LHk18XPL-9@-i)@gs@iMLuoCm-9Wz>BEHA2kLW-~z-G8Lfpu{qX2%lpPX}w5!SOG}Ra{5}u!Wm*1#-7;r_8rR0(WuE_$$-4_4ll3JsjL;q|i3-Kz`km_}9c>NV!3B^6dbYW}F6&|x73X8XNqeo!BNjwVpYGAWUrOZm}CFGlFVeME}H1R0R&)(V~?(OxOxZ3jno8h0H>$8JDzW~>RQ%AJ{YF71s*(Cb-FRq*oi1A!)IB}<FL_q>a$`JU<W&dS#T`3!c*S)a$AmVQmkcqvScAF~YtxPO`=TvWVy66^)6j%T4_XWE&m$bnh&lQ}$6`CZMwGFw!Q0k4eSSnHJO+-p*O5!0#*(|RSTS+r2gPn(V!6veb{!^eJBxaMLScG8Yf129>CL!U$m=>+#(t8molP(yys=?+`KF68(O(Sm#WMQ4w-+xGi1>Hopf8b>KW}ClcB4AlE#d^5?F8@BImDg>tZJ|c*41MnEKH5b8p!qIomD=Q2-nBRS(5yIqgg0Y`oCo>7sTLg$PsdQtfk-w@E|cOB(+wf1B{=&F)u<2d6pN5*dq!$U>Tl{6UK9XM!rVRtQEnCGeRq&w=79BW>jjrNkm`Ltu*26&TVkS0Hty_AF@T1#N^PMh%wWGWk{7@D+M5BteXK46e;=V+TCya!Lp!?X+H#Z}m6}=H<<f|B4TIE*zo&b(gItNCpE<&M0<q_m%=*AB#)G1Ewo%Nq!{on}6Di4p)t^UuQ;~=SU2DiZK2XEi=R&kR(jU$$@VE^k*WVz5r(PqI%(}-F=-M^rFtiakCRNg_o#abAVlFrWD3RF1dNZ~gDc_(Y'
        b'o4V#cyhvm%pkPVv2(M@+*=Md^K*Xx#ooyztxd4H_Jh;!~K4qQiq{A$KtBP#^${z1Vm@JYpnXaWEVCll`whuT;GdcWX>odwv>{emB`2tk=@X}@V2!Mj2zYf(R$1q}{lE8+h%jBY>J`!s1DQd9WDN$My=767DkATzcNAP6S1syIgXNK}^EeefBKL0ZAYfifs$<q2s4C3NfY`BJ|rd8uF13jsncjTFK<Xn{+RPo87<QAl#d@ok?e10|nBgO(qs1A&yO08qG6XhlS976Uec22Ffkz4e=3opNlWL9+|K<$iwq&PmSJ8jGf=Y$zIW@j0{fP)g0_+bFD;1A7~bc<jyT(CbR_$%zrb|=DN1ys967i>SLt<m#1MrXP=n9cTy<dI*Lzz~@ntCnW>Z;#eK+1+kjjlE$&f@x$Casd2!A6%gGWLn6p`_u562L&P7p7!%IF64)*9f~1<x&<|p^XaBp>S<e~iXzAe<5BZKC-CU1pl<;y4IsZM^`w;qd8+qg`PqxcCEHxD$BGs<H8-0SL`wle!D#GHE8mcHk=+kxFz+KtSxaMyn1Q^zl|uc6<YkD2+8KL_L`Qn$Pk6o8b#Lmrqzg7}X90*KD0Jw#l}6WB>nbI|?)2qx<83KA4^B_a*S5*8>SmYaTK#U`4t;iJ8d|0{a8e}$P@$>#O#=p^VdwX4R7>n*ejoX&2)z&t>3RIjhQ7~5%Q;~^kq-ii5-8pe-)%c@$pPp2Gh00}wtMwid|Z1AqJz^6p@jQYdB7I+mFRN`VF58mcyoEhjB|<Q4R(%<$blvb`ND?YgvWmEiUud9|3;tfWsMOdp{tCROWuJmUkV)u6CKh3$Lv&`w_*ku0!5&VVm(7-uN0=2t=yEq=m10lfEFUxdOwP_b4nyDXRR)GqLH{1_T)pCci8<gi<`i8!Z~%oFDd?d{o{aWEvsO@<&;w0HPLErD)0?uvxSuZbIfN$yb$)Va7~TUlH-Mp'
        b'umRAKe#)T9koOtnZ!!IriO?ZbF|JZ5=U<lj+36D_?Gm`$k7C=KIwi3a!eltWh`S0vl6r;lt!(j7{Ctz8538Csiiu<ITFq_&Da_3eLOz;zz)GEII<tr;unfHyXGvoeT%@2#r-YGuu<20Z|Km3xsi0^P^v;rOmO+;z%QH$w9Lg7tX+?^25ldIfw=EA%1d9Hk3HQ^G&<cZf(#-^vskvrW0hOq*J-N}*J|lyPxj{?(@CcssK*Qb`!dj*8pa<q(=~xgT0%K$QLRmu}Q$HQO#@;PM@rPjf4BLsh)T4s;2FF!lzvm78$W=%PR^ga2zC!(Bm<D7}B=q(?*=8Uy*tWl(`kJbQ(xE@!*lhahgbw=X_QCc1R}(%EV%t*bkUbucaHA<bMd}EQV;*IWC(r6B%!N7d5ka1|I=hUL#(Nm<@bb-*e9hzr61HU5vB?xl^W-2?bI_FsezeMt3fTw$zqg|V%^;Vd3W_^i7^!Fy+F(n_xtpE9B*~VYi8N<7ZaebO7G)B5W>XGt`g4(r)XT@38R;=&lUO_{bKS8QhO||bC}6^&9@E{PcJ1RjD9`Mw4`OB(GBX;jcT~<gil)ib^>n$By*=EeyRQRc`Pg>%A5VL_G<;QIKL)f~5cuhH+;(Aqq4ca=wTNUi@g;6rGQ-HPM7~u4z#ChjTMGJ9HI&be>%Z6?iE$MB<~CVF1K$bwCwrbHBR*h^!79$>@W))zA5H%`-kZ-azl!@ndRMF0ibs|IDFy3Y<)=;V!JfGrfCn~)IxPnI-!h_ROh5l-k;2$yq;|KHO3*LdSQ>y-T5FvpurA1*LgsQL`AnSgDe9KHa1fThSc#WJ(z_#CT@BGcCBQ;^*8t7qU;Ax6vuls@$Kv(5A8G{X@?3YfQTe(F^X$c&j6H+W_r<pw%5~L$)_xC*r}o88maO7`?g&V~f>1PO8Ec>V+Wz%S2>T9m1mDB^9ylH$WYtioob%D<=EMJdm&=55'
        b'CEBHuT+caYeLeEaKHenK(_%j*@nkb~SbAEPh0vfn=JvX38E9@^d@R(#D=JkvYw|jGF+!W@1<EtlmuE|S03JF?Zu3l`dgWPHlI6f%mv8~VHNPO~hCIN;Zxa8}2p&tXH;BqsUfz*H>6kkyKrJG4zRX?&fr{Ea*AIvgB)4uzZ@QdUg99$AtFf5<L5Dsi>`5d#2D6vscyy#5BZ>Q|CRl(1XqV}tp~r0Y2<iB1A90N|Vk=l|ktymnWX_x*GJmMaQcd{Qk|OxmuokBwee*ENk74^v&Z)I7+}tsBLOgzen}GT#D@9cM>HlCFaR2'
    )
    raw = decompress(b85decode(table))
    n = 8593
    stop = (n+7)//8
    mask = int.from_bytes(raw[:stop],'little')
    count = mask.bit_count()
    check(mask>>n==0 and len(raw)==stop+8*count, 'table')
    planes = [raw[stop+k*count:stop+(k+1)*count] for k in range(8)]
    nonzero = (int.from_bytes(bytes(row),'little') for row in zip(*planes))
    codes = (next(nonzero) if mask>>i&1 else 0 for i in range(n))
    stream = ((x>>1) ^ -(x&1) for x in codes)

    def read(*shape):
        if not shape:
            return next(stream)
        return [read(*shape[1:]) for _ in range(shape[0])]

    D = 100000000
    # Head 5, transfer half-width 3, central support n = 5 + 3*3 + 1.
    n = 15
    B = range(n+6)
    letters = range(5)
    r = read(5) + [D]*17
    check(min(r)>0, 'conductance')

    def family(skew):
        rows, tail = read(5,5,3), read(3)
        check(not any(rows[0][0]), 'vacuum row')
        out = []
        for a in letters:
            mat = [[0 for _ in B] for _ in B]
            for i in B:
                row = rows[a][i] if i<5 else tail
                for j, x in enumerate(row, i+int(skew)):
                    if j in B:
                        mat[i][j] = x
                        mat[j][i] = -x if skew else x
            out.append(mat)
        return out

    K, Y = family(False), family(True)
    u = 4
    letters = range(6)
    height = [0,1,2,3,4,2]
    C, F = read(6,6,u,u), read(6,6,u,u)
    R, S = read(5,5,u,u), read(5,5,u,u)

    shifts = ['R00', 'L00', 'L30', 'R03', 'L03']
    terms = []
    for code in shifts:
        way,i,j = code
        check(way in ('L','R') and i in '0123' and j in '0123', 'shift')
        terms.append((way,int(i),int(j),read(6,6,3,6,2)))
    pre = [z for z in terms if z[0]=='L']
    post = [z for z in terms if z[0]=='R']

    def bias(term,k,l):
        a,b,r = k
        _,c,s = l
        if term[0]=='L':
            a,c,r,s = c,a,s,r
        x,z = term[3][a][b][r][c]
        return x+s*z

    for term in terms:
        check(not bias(term,(0,0,0),(0,0,0)), 'vacuum shift')
    colors = range(4)
    masks = range(16)
    adjacent = [sum(1<<j for j in colors if (i+j)%4<2) for i in colors]
    slots = [[(x&mask).bit_count() for mask in adjacent] for x in masks]

    def birth(a,b):
        return 0 if a==4 else max(2*(b-a),int(a==b>0))

    def symbol(x):
        return 5 if x in (5,10) else x.bit_count()

    def label(x,y):
        a,b = symbol(x),symbol(y)
        if 5 in (a,b):
            r = 0
            if {a,b}=={2,5}:
                v,w = (x,y) if a==2 else (y,x)
                r = int(any(slots[v][i]==2 and w>>i&1 for i in colors))
        else:
            total = sum(slots[y][i] for i in colors if not x>>i&1)
            r = total-birth(a,b)
        return a,b,r

    def arrivals(k):
        a,b,r = k
        u,v = height[a],height[b]
        return birth(u,v)+(int(0<u<4 and 0<v<4) if 5 in (a,b) else r)

    keys = {(x,y):label(x,y) for x,y in product(masks,repeat=2)}
    edges = set(keys.values())
    check(all(arrivals(e)==sum(slots[y][i] for i in colors if not x>>i&1)
              for (x,y),e in keys.items()), 'arrival counts')
    triples = [(k,l) for k in edges for l in edges if k[1]==l[0]]
    outer = {(a,b,r) for a,b,r in edges if r==0 or (a,b,r+1) not in edges}
    check(all(0<=r<=2 and (r!=2 or (a,b,0) in edges) for a,b,r in edges), 'labels')
    cases = set()
    for x,y,z in product(masks,repeat=3):
        moves = {}
        for i in colors:
            h = q if y>>i&1 else p*(slots[x][i]+slots[z][i])
            if h:
                t = y^(1<<i)
                dest = keys[x,t],keys[t,z]
                moves[dest] = moves.get(dest,0)+2*h
        cases.add((keys[x,y],keys[y,z],tuple(sorted(moves.items()))))

    def dot(u,v):
        return sum(x*y for x,y in zip(u,v))

    def mul(A,B):
        cols = list(zip(*B))
        return [[dot(row,col) for col in cols] for row in A]

    # J and P are scaled by D and D^2, G by 2qD.
    L = [[r[i]+r[i+1] if i==j else -r[max(i,j)] if abs(i-j)==1 else 0
          for j in B] for i in B]
    J, P, A, G = {}, {}, {}, {}
    for k in edges:
        a,b,m = k
        def block(Z,H):
            base = Z[a][b]
            if not m: return base
            check(a>0 and b>0, 'tag')
            tagged = H[a-1][b-1]
            return [[base[i][j]+m*(tagged[i][j]-base[i][j])
                     for j in range(u)] for i in range(u)]
        U0, V0 = block(C,R),block(F,S)
        h = height[a]
        U = [row[:] for row in K[h]]
        V = [[2*q*Y[h][i][j] + q*h*(K[max(0,h-1)][i][j]-K[h][i][j])
              + 2*p*arrivals(k)*(K[min(4,h+1)][i][j]-K[h][i][j])
              for j in B] for i in B]
        for i,j in product(range(u), repeat=2):
            x = U0[i][j]
            check(x==0 or ((a or b) and abs(i-j)<=2), 'C corner')
            check(V0[i][j]==0 or abs(i-j)<=3, 'F corner')
            U[i][j] += x
            V[i][j] += 2*q*V0[i][j]
        J[k], G[k] = U,V
        # P L = L A^T, so the reversed prefix must use A.
        for out, matrix in ((P,U),(A,list(zip(*U)))):
            Z = mul(L,matrix)
            out[k] = [[D*D*(i==j)-Z[i][j] for j in B] for i in B]

    check(not any(G[0,0,0][0]) and not any(row[0] for row in G[0,0,0]), 'vacuum')
    survival = 1-Fraction(sum(row[0] for row in mul(P[0,1,0],P[1,0,0])), D**4)
    check(survival>0, 'singleton')

    # The first n rows of a two-factor product need only the first
    # n+3 intermediate coordinates and the first n+6 input coordinates.
    W, left, right = {}, {a:set() for a in letters}, {a:set() for a in letters}
    for k,l in triples:
        a,c = k[0],l[1]
        # Individual factors may be signed. Products in both orientations
        # must be nonnegative. Column 12 is already in the common tail.
        for result, front, back in ((right[a],P[k],P[l]),(left[c],A[l],A[k])):
            pair = mul(front,back)
            check(all(min(row[:13])>=0 for row in pair), 'product')
            if k in outer and l in outer:
                cols = zip(*pair[:n])
                if result is left[c]:
                    entry, indices = l,[z[1] for z in pre]
                else:
                    entry, indices = k,[z[2] for z in post]
                for j,v in enumerate(cols):
                    tail = tuple(back[i][j] for i in indices)
                    result.add((v,entry if any(tail) else None,tail))
        Z = mul(J[k][:n],P[l])
        W[k,l] = [[Z[i][j]+D*D*J[l][i][j] for j in range(n)] for i in range(n)]

    # Lower-bound each x dot y/(R S). Round y/S down. Round x/R
    # up for negative multipliers and down for the others. The absolute
    # bound Q*(Q+n+2*len(pre))<H leaves room for one packed limb after biasing by H.
    Q, H = 1<<30, 1<<63
    check(Q*(Q+n+2*len(pre))<H, 'packed width')
    tested = direct = 0
    for key in edges:
        a = key[0]
        X = []
        for v,tag,tail in sorted(left[a],key=repr):
            x = list(v)
            for term,h in zip(pre,tail):
                z = D*h*bias(term,tag,key) if h else 0
                x.extend((max(z,0),max(-z,0)))
            X.append(x)
        check(all(min(x)>=0 for x in X), 'left vector')
        R = max(map(sum,X))//Q+1

        def pack(values):
            return sum(v << (64*i) for i,v in enumerate(values))

        tops = H*pack([1]*len(X))
        rows = [(pack(v//R for v in row),pack((v+R-1)//R for v in row)) for row in zip(*X)]
        for k,l,rates in cases:
            if k!=key: continue
            c = l[1]
            add = mul(G[k][:n],P[l])
            sub = mul(list(zip(*A[k]))[:n],G[l])
            z = W[k,l]
            moves = [(W[f,g],h) for (f,g),h in rates]
            # T has denominator 2qD^3.
            T = [[add[i][j]-sub[i][j]+sum(v*(w[i][j]-z[i][j]) for w,v in moves)
                  for j in range(n)] for i in range(n)]
            for term in terms:
                _,i,j,_ = term
                T[i][j] += 2*q*D*D*bias(term,k,l)
            sparse = [(i,j,t) for i,row in enumerate(T) for j,t in enumerate(row) if t]
            tested += len(X)*len(right[c])
            for v,tag,tail in right[c]:
                y = [0]*n
                for i,j,t in sparse:
                    if v[j]: y[i] += t*v[j]
                for term,h in zip(post,tail):
                    if h:
                        z = 2*q*D*D*h*bias(term,l,tag)
                        y = [b-z*u for b,u in zip(y,A[k][term[1]])]
                for term in pre:
                    z = 2*q*D*dot(P[l][term[2]],v)
                    y.extend((-z,z))
                if min(y)>=0: continue
                S = max(map(abs,y))//Q+1
                digits = tops + sum(row[z<0]*(z//S) for z,row in zip(y,rows))
                # Unset top bits need direct checks with full integers.
                flags = tops & ~digits
                while flags:
                    idx = (flags.bit_length()-1)//64
                    check(dot(X[idx],y)>=0, 'pairing')
                    flags ^= H << (64*idx)
                    direct += 1
    return dict(rate=Fraction(p,q), survival=survival, pairings=tested, direct=direct)


if __name__ == '__main__':
    print(verify_upper())
