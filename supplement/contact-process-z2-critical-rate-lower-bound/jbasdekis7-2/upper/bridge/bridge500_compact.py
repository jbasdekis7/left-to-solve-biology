def verify_upper(p=1, q=2):
    """Check the square-lattice bound for rate p/q per occupied neighbor.

    A little-endian bit mask marks the nonzero terms among 75007 integers.
    For these terms the eight byte planes of 2*abs(x)-(x<0) follow, low first.
    Its order is r[5], K[5,5,3], Ktail[3], Y[5,5,3], Ytail[3],
    C,F[6,6,u,u], R,S[5,5,u,u], bias[terms,6,6,3,6,2]. All arrays are row-major.
    U[quads,6,6,3,6,2,6,2] stores four-row shifts. Last come
    259 six-row terms of twelve integers each.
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
        b'000010RR90|NsC0{{Roc@;^AY{%_(4(FHUxu)#EJDp2gD$6C35N|38X`<}Z`6pcs!OP_~%EpLeJAo<%UmBDzc);pf5)ec^PR-!ubhs#QrPDaoj^-<6HMX5~qIS~Q#9UQuO1`%WW2wn44Kv-N{qeIy=$o2Yd_fOvc$3zQV(XhqC-gd==u7V5-+}&j}R~JLFGO7`Gst8(o-x#Y&=ew_$Bmn?%?v0>SsnhUj!>eQ$k<|0IC}Z8&=$q$g5_0UY?h~vYAp-+v5&G>l#RStO4Y}>)(~+*8e5Glr`bR;RfpxWPiaEG}Er&!K$d`@F9l?%Psa?8~n6E_3HXL(D{x2ZtoUoX`UY0YwN~(Ra<XGy)21Z>PzBP+NTRs3Ks^x}oiu47C5@GFe88Sf0(5OK5riSj&RI-@LJouP2yT>(SPoqnu05Ql{zhlnjU>4toTpR#E7F`$1Q7Q^G2?Q?<ECm}@YSslK@$2ZYp?qB~GfjvTP13*{DzG@~LyY3}XSFdCr=D1B{<$pjr7!~A)v?lyDV2_axj4mv`bru-DmhlQRdnZoN_r<TUsoWj8CT-#ga)fe%=L=4CuSnsKRoRv;tD!p$~m(#rYiu~a@758oly0crfnta&~PLXfrvU{kb|+%@U6t{h0Z04L0APUwPDniCSNtF43ZTcAS@h{b9z$;IGUp;A=;gcY7nVd@rCiBmix$WcTnY7O0jbwjL4(t*AEq|c-XppJ_Nkk22g(R7T!g~lKIg<y`AseG7`Ms=|jUgF3YQwuY(y|oG=6<rkgkVEFkEqp%R}+$kQY6nk(kG6jU9g<k2Nc06ghSWG|Vdaf!P-oAPogAFHOz=ljffb&YSzE{%xTYS!bXewyH}!er;OB7Nvb#*T&6+DC_5U(ln(?;U8$@ED#b`x$(Suy?i}ROk_wnExhtaE|Aw1*)Fhsn^X-xLBXxmB^o58Bd0pVR$Ln!>_S(qu9@geu-)u04{3q'
        b'Xlc7-*Daa5&UC?*TE**uS=1iO6;-e-IOEi<2ga-PlZBms1Z1PxOTuElC+fr10d`4#5}^s@MUHW-F}E871^PM^-qSi^qK@&vJ`JtmD3og|Q4$PJ=`zh@J6^fvFbCN`aR%ZK@J`n}8XF2){W!B^fGtd>lZ%us7w2zTeQPH1vXQ!c=qYskkIkpYsn*yww1t<kNOft5g}{4Vx7)^&%SQj;;#)Z8sIgyVQ>j9Y2)DLa<xe4HXVTL`DQZAS7fd|hY)d&u(nSJ7UIq>U*l=2?jaj7kmsK6+6HQk3b`m$?h~7qRC3<rOsUh>sLimg&V-Pq+c#axv2oD<ayGhw(f*v3ZEaZO!LOps)l@ZS|H=$<6vTGyf_x0X#f}B7fSencgiZHH3ycCIs|5IR`awW09Cp8X3tU$p&BMYuvijR%h$;32rM?H1#W?*{Z!=Gf*drH?-IfV=kbcwd6X)v%Z`D_LLF*{z1XCHQCyU`mZvM0zP3-H!g(9T#8y-UBR(o*Z_u<pBBOrMt8Y>_?Z=-7aFqngf-%PK{Aetyz3p~M<s<Yc<#(^jIyyw(Ca%|u8cfA59OI0__CS`(aSVRYCOygpZlSQaK&uG%l-Px`X@qSBhM?9t9u?bkA%id_Vnpae&yy}LJCTtzftC&VZaQ!<fpf7g=;oENx!b_0L6PK8j2Af1ehf@h?SKE~}n!$7x(m_WurW?E<-1Hp|-qckK=(slw95K{G=$#$$e+>6haRD>gJ0I{41$j)C;`gvt?u1<)?&r-&Z`{NP;4xjHrA9I1Q<*H-64omK_Kd@`#>%3GOMsy$kqhPgetlTt3UE2{v%c<_UM&QJ5+pVrxn^`6W7E%ujt}-+^Y;mbDw@xmQQZcSv#j1x?(5JGF6q&md!Q>YS>x7!{qyZw<jBMm8uT<p&6p)QH<Uev)=l_rA=J8mVZH|?d{NN#X0uM02O&(PHhFe2iYm)WdlN1QYhL)OTTCqy2'
        b'6fUl=bA|^>-G+q=bNCAt7<~$gytR~QkJcaB?Z8E&!7j(hDcFO@UfAm^G$T1rPJe_RaC;ud^gp1PON$0rIW$swv>ni;)uKdHHacONb*2OQzl*;n<sD$Y$eH~L*db=~0O$4j`qEfbD*fm#R?FxlR695ip^geDBoJcEpJUOA2z{NL9jKv+#P!-4HotFu7fjTL^DQH)kcVVZj9->0bJ8(2wv1KNJaR7v&L+aqbo6Jb%;Lj~(rxCmAVx2Z!5JdBQa(~jS+SfQcx~0HzgG*c<h?sf9%nvsUV1*)=l|nHEFy+>=q?g^M|xxi>ZQNA*<_^`Jv>KIAB{1VjpHlV(#0k?oba6Sg=CX{AAD(ZnX>^=3kmCAMaF%ku!uj}gHv`|4KE%M1!k;|q8TUPa6jBbrC&8>k1)@lJXH@OGYxbnGly_@NACqGR1=_I?$s6S-k?Ao7Mpky29NN0CImnUf2?xM&o1YnIJ5*~xcD34YpKNa^`|WF*nwG?V3j-{kfcF6=M&QtD1Fywxt<szPUu)f^rxX%F@Z7b8q4ijGCoUd0E>$}Y}QIwB{<ddj~Xef+dx+;={%PqEMUNYGQXp_1mi_S+CF?no+=|P2j?FrLtsIjk19`?B6%kH@H>>7J3{_x@U&8Gi2aDy0!Pn;v=HxpB!U%^3yPCZ$9~$kUAQ$oVUY*f))G`29Zv*H0GeyU5394d3rN_q&s@B#fuYAP{CC0D{vdi=U`lo^ywAM<RA&-)4(?fG@vL|CoP!y%r>NXy+^Y*5YGaHH>G$A~Q;-=syKl+rE;3hy$gW3Wx+HWECfASDqL)o4jv<?7TFEhCqddIIQQnkt>G92vfEo8WMjdyfbHSAt)!ErALFcR!{j5z8-P;8FC%wg<jg&h&1xixe<WWcJ$PZa~-Pchn7~}eitvI}{vw}McQ0mVdiu_FK_iF22c_R0x_q)*tYn`?S*Mx`Zu)~#^aH5#|_iZ~^F5J~M'
        b'EtM;NzDPurT0FEU8?HS%>*jQ7^lR(=1oSK6a^xK=oQ@~FtWPJL@W67kpobqfH|z|0*r2AKsv&l$GHup3l<q?1)qc8u9PX(55E^+{%x|#eCTa4zhc+s=${tYv3HDtH^^q3;sRsz`p8VEWkaAq4$2B??W`GVv_yQQ1*xaB=Q@mKw8CcXFtaSXf9z=PUm^+IrS51wER3vsKKy)2x9rXj34waD0!sMUmX#P~qQ_dz4Ho4V==kG1#p6nnf<e<6I>pF^(u`NPmnIj6-kW&u^!RUQO&L^IuryXbNPT~eLv~2$_t_?tS?K}arqxDnv%pd={Mk=kV5vX*=P+mraHV))ku?I-?;%f5K=Gy}=#Y8ZfvH6^yz<YIhq!XDgYWsY}&LaUMaS3(4A!)0y2o>N^9o3#@R0(aEbD02~e{YHGdL2=^h6)Q?QroSdu1XV?9vy?hr*m{rl8Q05>SC!yha)hX&Zg`5<mFnC^Y^vAVE(sDd&EJjuT{~Yz&1G^-^{cS%4cWd=|sRs{Y3|;2YK%eNT&O@%{x_y0{^x{0jCoTM=Q^uG+rT3_k;{!02(6BvW5nVg!ysMU;O3}$4;sk?MYU~831hI!vWK_6H?R<OslQ_65SYHz(jWg(=k{{hA?M$@`H>qerCT7?pci$gt75y0Tc&euK)%Yx26!y1`6uqAqKHn86E;0HHiKS1)^TA8rq?F9DOl0e~aGfBhKghQvfW3i=Jlb-O-(gE?8tszCeaO5NM%p*lcfR`;zN4d#sTBd0B}LTMS^0cDld*mu4yFm`$b>aB-<*rcA5I%a`G#R;T18`H(@<M>VCA?^S)L9r5@OM0$o7Ytk1E;ZUL}x9tD`&X3LKKADfCXs82w@-4Q43p7L!Bt!YZ$dk*=KOPEI?fiM{y~E1FmI`4C^VZm|B{^cU81vGnGG=%oUkuC+S+wCw+?fPdORN^nr=V!o;zQiRd!sUPGWB6uZZ0T&@JhDG'
        b'EJ|>LMXy@;QUo2P;m%YZk4aoqEfWeU=}Kcf_9A^fm))w~B~vLR0-^-u<~lZu?zDgpXV8C*u9eu82$>#SalWrkO~!<ouylOxV5dxxio!nNn#^Yk#IF^2()R6JY9Q*Nd(i#@`A!p}H<|uWSsA*oIx6Kroylsb1SV(>TANC*1=`-atk-@k^kj>)r6x2c0q6k8XtKk(@%_~|KF)`cEuD_gS)aEi^6<2kRv2FlUC9_g*Vl;Q>R)>#3%aDSyuU<$Ff-JEH6f>8`A%vx<fzN#e8!QWXmAA{6F@{q>QqmKok7Qg18TTAJ5Ez(Y71^(h-PSw_L$)3WzSowuK<qNHh9_r;dSJ{=O#>YX)W~_P^W8&rj4NUaH&O-fi;<jbXKF8t}@6MH{A=Ynqk7HJ2oFz$AdRVmP5#Y1f&SVm<Ana1tMSLP?usj&aTIPqDwp>Mjp@X00yrJI`<JEK?9}Be9H%si0=KwOj|yf$KMxXjz;Z^%mGmf1J&NTD^dT4m|6XH1HMbSO3J5KS^)|J2;zpu#)oTaX4hn@0>YLzOw@_-HKn=SHXAyzk9R3IQr@JYR$)wJqaMS?=#fI1KR!N+f<L{>5Z4gJdM$E)%G+^!4e_enFLjjlY0Si%Q5XJwhu&EbQCPp8zU0ti5C?hJ4I%_CTb%wz$@x;59>!<vo@8~HMBkmG>SGsG&T)r$%uAA>%8|_22r9V%!8&9U=7C4A%F<)$MocpcVKHLwmN<P`VyUgiY#5gzCf~bETUQFlDKwv@q<ftC7h*sS<2^+;VBgFkT^ArqfrMwQ{<``qV;YjQP3i}lQ6royCSh(V5<{Oqh|t0u-v`=m(ehc7nrZhI0ITruE9^rPZ%pC9s6}BIBdV!kR=f7E`(w1@3ZPT%k6~xlXnb$fCHJa25i^^y`Zq_{Vd>;ftRL20Z=h>5!uUzmSk_j?M49<*JOca@@hNHI6{VMzT?l^PsRJD@?hj4`<7ASa'
        b'E+3QgK|e+dY4@8P#iZVV7f^LKHZqB~Q-9snELHx}vv7??qzD1x%W~d03}p@~Ui4Di+fb}rOus0?wHO-Tb2qo{Tz{GsJJd59J7h$Kp%@)99*5uo23PDS{=~|Bg@q1<d>(u?&#F=AI7USNz**a*jcO*Oc>kg0M^-*YLs?*TQccK|Tk)9Q4#yf<K|7bQpanZZR@|9e2iy>G)g1hxr8Fip*vk;xsMcdjUEum`e;OUc8Ri{w3wS6^UDC}3DVnLG!VUk3keEPeOI4`2j=g5S2E?xVbp6E<ssWU}Gy-~CK6m=_?%t?GUv{XAt1)Q{K`ab(JnraYi$`jh$B`ayH8x042}Q#F-z)NwHEtZ&gu*4MJ>o87_A}VQ+X4z4h64gFFeu|b*zMF4;96$-GEQNGCB9ZRI;%}huqTja{k$2=ZDO7y^{BqA=UdOf66&ZX&zRJtKK(6Vl7bBdVnxQv-Vhn&DL=YMV#=+11T{BD?M+W1+)si5@Nv3FNlmW)jxkz%L#W-H>#4aja^f-u7!QEQULe`K34D}J)Y@I$rm+!P;7x)%=(@>Pu>wEd_@l7OJq>p6Bz}K(B4P;Y`0n^@(UQntCV)9|cHemTEc?J6rb)=^l{gfahjMX2!yO<L_KqUGz_N&1&oU=lwQW4IgGl?4O~VC+=3IU&zCXo(U%Y2au@?FWf7Q0SFQ6{Ubr@*%;P~2RW}_)ZRWv(>j^RdqgeeYTIAs<;<msQ>+h-h<aWk=fY#~yTR|>&_g8CszIm#uOiAH;1EX{6Yy1<p&=pr<X-z7>0w9o6GC{iM`J;;C=i2nOD_X7YXyp_?yDrJr*`6uLoc`^@u!(2eZQ&P?rZjvof$gqVvTST+%$iv}kpCZrUEi)#FME#VRA;bLkOZT`IxadJHP@MmDYKZB=Edp$r+RC3`oxkg@2TtQvVmzCLV~ff>Jd~dO1Xyx4oMtL1k#ZJSW!*5vyq68*piM4Qhf=F<'
        b'EX}H+YKh17lLuWITr2ZKy}zh24()1qd||;JG6;+tv;eh%6A<xfMHVNO%B;;qv-h<5=XtjKyli$!Xdtw{4<CzA>xu7sWAzN5SzTMnhYJF==RsWoP}_r%q9vzFX_5yzY3cw-mIaZ6<F(oK*~?iO8$=)bePHgim<iGsNb|U9Vb>$5?{o!BFfR_K&NHS-Ie10(+^{%vt?^k-!8u33<`P0fGIcLX>P%2zt567reh?Rj(gNJOonh5J4NE5xYK3CE!E7}IDe~p)ZHMjBD$D9v^1Lu5suY+WjoFI|c__`B5b#1;DC$irbs_Dxm@P!_Td0kh@K9FUv<y#XoDxBzM0fV2%fc=Gi;R+JNH)imPj-~~D=fIUL3G?ugvB^Y@k}O}qBJTYtLG_NNNfYvdJsL{5Dj&oFxb%oekze?4V#y*)z?&9zUBYZ`lQ$pIJ#Zv_eYn(vq{@tC9Nzd#WQyKnRJtSssQ#=0Nzo5LLAE0>l^xmZ>0Z-)XEFYB=p8UwV+DGN-l5WG{~)k<KWe$LTg*8sw^f<tBHiGu{stFdTi8eD8*$;+<J$ub!?AiCrV>dwNL!5G77JicQd;AgwM1!AlrB5miYnd5Sa#Y3baVtfk3}grqTVVPQs9nI|)vU2YJ)zl`@Z*JO-0>@m2Ln+})DnGe7G_5xdlaZqpt?gRf|42@-TDN1X`JaRqoi!sT;hc44{bIht+)A_ehG9gG1m?|7#i(XIP5a+rq)6n{&;5qtyLTh1&Lqzop*1LD>rq8E&jy^o1hr^hSErgIJ)Gk0XOvG3e%F35GLsysB)b`SU2yZzmK;O_Odr7h?BQYZ%yJe3gD11)3ZmdX8NnO*$gDGC66WhJV;&km$+fRFDszzk)QP67Ap@lCBCJ!5<MA6%&e&t!a-n5uj66Id(C72+7SF%kb)YO5`zVmmQJ3!zb1H+|lWu<Y3}PfFd514<<gt&jyVcags6+HDsQZX9AZ-%3zu'
        b'Gx(YyeroN|%Y)W9z~Jw;<lN|C=L%))X5N|Mke0@X#?}{6Ldfgv8ZkxUgmb$Krm73_pXdfZxrW!RR@Dx5lFEN??)_t&g5JW-1>$iYg(hu@QBaY%?TN!sr&s`~80h25_#kKOJnwxpb{l8}rhfh-r4Cb;SSjtSkg?x@wGXpXJH;C^Z;N}4B1k|QKdJ>XdqPJ{8k+;tR2oOIyT{66;mE2aZFGq8NeRG&e7C{JuoI6Ax2D$k#0!8MJ!H%PNic<>o-7h>2*Z})Wdj*trflPV9|j!$EQWU@ZJ@TGa?6ebN3~r9ACt}H?wX^z2X?0Q$>MT?w~J?_0fimshz_qyj=BMA`o{mAY4dPV_607AEUx4@g(75kr+ePs)zx=MRfk!l?2Ls9ZLXapCI(V?v+S+^6BUH2;q8|^;qM|Y%-#3Hni%rb0SI&^$CNwOCnRftONaZsQ3;{Yh!p<NZ66aTw|QI{oIQfDS0Qu1ELzOLcSQ@0pt#>1aW?v|IC;M<FLW~Lzx_UPEOsR3052?u3{1&D`v`(_Lwj4O(%)=N*3TzlCver671+L`@Q*WI${>|pd>|LAF5~R^DBAg_EQ-0Op)WR;LoC{I=qn0>I^rEAn-Q&1)800=!Y(@gsHGBo;loQZk^x&4E8+dJQ)Q*`ZEt(a`jrMisWs7#<|aa8;c+FQ!9%#+Gx0qbs2@Zq>g_a=(=YVy=C;HKNiY+GV@Umap!L5X7*3~$+ONo~T}N#mRE|K_@##Er;uk9BKPw$^@9Ux=$+#~=QQRt@<+QD1yy-P=?P3k(z~U*)$0A^7#ZI7Pvc0W<teGIS!spZpsxkxs<h5P4aO%<#!Ia+ds70Tzb7LH$bzM<vj<r6A*=EPy)uK+df_!h5Rb=^+&}<2TZRmcL7n;W>sSpjyTM|mhuIn!>5<>H;Ns<8o+7}@o^m-gK+B8Z0YyuVB0ju^G#7A{$1LMoFad|eyri`E&S~kyx)PX!_'
        b'+JgUPLYS1RPQXeMiyVZc0W1Lg!2(k@>bZwVFcWQeijZWQkJJ~GS6)KJursAdM=b^;2^TxGj}4r~KM)r6QTpMYpVR9jj&s@sgYf0|ahJZCBetlwI=?9pC@8ko@dV=3IT^;Cn0jTtu8!Ny66q?#U3N0!*yerrlM{M~|EB**`vizfK=sS<SidU&om4K3A_ywXi8uWL7D?nxye$nBaLs9qYH%lp<+QNrksl)SUPKf%h5d1eSG}U3IhE@QXwEl{V@n`mKGL-6ak@KsMien1AW`Yrm!j%*SiT%p3}UFyvL4lo5&aDWV)o$n)StI4GTQR3CVPNBOl-j!@j{Hj;!U20oV$u3q_t9G$Ym4_F~ZBYV*m}p**iP4^)TdbUq<NSC(y;uz6f1+E}0b(Za79UO)}4(O|dG)$#`PU<u^NOW30Wh!x!e;O*$Z~kSe)06m8A%AAWz90jhX7o|{6`9vvYVEH)E1kF>%Sh9S{eO`JP?JkvT?69H)utpyS+_JeSS0R`DA3vej5Me99KV57EGvf;j`miSNPr&mF+bXszl6v|+Fj5!=k&yax)#qM(szfGpW%5we^J3D$7L4*DL6d|tyzTO2+Dvr5Ba*K^*LDcLm_vOFEQKDW%<Ps>MAE;&Ct)+8gk>-u{4+{TovUWF@e8zqYv-f@4Od+NLI5@$>E!7tfI0-lc=`~Xyl6sI(VH30CQZm~8RE7(V88P${A{81L-u+T=_`+c{Dg-*U8j{}28D*?5vG~2S?9NKeQd+SGc}_OlXMQpJ$K2&nk$@+I%5_OPW|v#xfixlUw)fBkaF)3Q`iV^|0-V4zK21-xl=q=!UEFM^Vu-RvoGNNPU#+4Y3>q+g38cYoHQ0RR3c}-OztU6o#3?pt@`V%~-;{FLux;JtQ3sNb&0q=3t#FtY6yaH0;Y2-*fdW5euEl;;a#UBO5IS3QQ-rh#Gjv^lgk0p;fVOA;9PThRFUfh|KoKb2'
        b'&ePFG>R;_IEJE2EAq{i>Cnu3z(T;m*T92SH*WiMP1KJ-zBQc1bgX}d)VI<k%-c*jzQGVNKG_@rmBI2OBPGbvjkbCD1Oup(EO9cXT@eIVK3#+gh0(vlW4t0u&+L~$(=V#;d7rVTqK^(;vFaJrKUJQY4yhG2+q-J%nDh&;wWug4xcYv)GG&x0ehXkICj8R#hF`^Iv1oS&s{TXX&FFeItYBC^PxBWlC>08Mdx7H2|RCzq{6HPSh`~-9Lg@)!V%QTDHgKiBWpjL@XmS#n-i|lK(?HALt4z!^5lFC<Zh9e*r4**kh%EdAxa4Gq?YgAi>DgGqaG$$;lS;^p-d;T`!vR(q@l4X@ovz^rOq5@dFaFJfnn4BbP-eu$@^+1o5bOI-A@$|(d7(4%9w!)yeWV;ZggUbId&?7N3QZ72vl0@%{WOi#N(+9lZ$rD8iGq6-xTdl-l6?Qk?=j@E7lrt_P>0r^(^4#)p3j-sr%#s&N)As4F=3YvMgl`xRnhA#^Isyl=m9Z2`5Yy?t&FW5C&pMhRPF;-8=ir_qWgcSbhY{A%+v=ARODwbVM}F;<N$mzst{M_kCcYSm#&~KF<bn!DLcJxHx_X&^Dbx@(WGwVw^fY&MxJldYAxPC)`aP9D#ylqfk5OP4zk(47Q(Eh&&+qRgs2M0IteLBe?c4ODT}9!e%yVcaoFrj*M$;6D6&Qr>Ua8xm79#!9Yi99jSXatcrdNu#%5=H=3r0f0Mc$P2V^9WLF~X7q!oDn%`uohyq|2(X=j26!G`25E4x-uD`hZY-(nwpK#=lk-&NMYIlyJ2af2x-RaXH2t_-E{a9b6uTldZFi`>5;^xXXG%x;zu<tdnfwP{9o0%9-zBP4Wy5Hpusb`dI98*Mg4i_1N+*l`H7_geqtp5Zv7et^c+nT>5f@8w=nwK6Ek4vZA(Zx)my=Y$7nh(3&wR8<dQ+PPvV_s>YP%rkz8|U5=UVC%ObW'
        b'07gXZ(O<YwHMtrE0V<NxY|jYlG6vX=ud7|S0GDxe`zh~+M)V^>Aqq1Fp{W2~f|-NpZR>SuKE!l!44PWwJGj0KmFv)?)+=R0H~<hhy|Xvm(X!B*O#a84wQ#tj7_t=dlLC18vU&FewuCxcc5S}(1V`Mk>(eS7{&4(PQhUNTbQpr}?XF+GtJdvNpF0COZX8<!#NF%p=@1T+E*dPUZX1LazB+nHvhJQL7w4#(s>YpfKi!0eTdJd?qe7V2!l=R1aLz+yWDWgR{F4A+Xm}?wPpN7vz7O<NzL?vH)^+KkANNDS$4#+gz?Sbfhyb4!Ny}<UZQ5viY22L+zmvY&@L8Qmk0$#X;Wy_%0$6G5A+7+N&5q)eo!d9e(+&f>`?i;5t@8=pI|K8lT3nmuapBXguAQLO9=2p6#Y?*=&VEQ5ATZ-#Ofb(R6IO+3WjbC!Bb>kwFzKerQb<2zllnCT_3EE-<Du)Ac3ExKteSQOj;e+2OQ=S@+OhW-%SJ)5xgsEKR}p7clG1zDve4;-Ao?MI>GtUIXiSeGW<QADc_Ox7wjqC%&bMoG_9uFacZNg?Q&9FgssL|n9P}#v@J3Am%1$DUkv98zAm)CgmC{_g=DLjhbO~Xa*N-Ib$&&CD-*I&j|CQwT?GRC66gRUBxRenlZAM5u6Yl5#jYK9Mdf5H9an*6Rnm4ykf+8p&BK$8dMkId^=;JD`<4^P8^}ptoIaQg<7;nme0D!jODP2huWS&g3H|{uf&p~jrK|eJbqJnVlk<9i&8z}<*Ihok$%i{d@6h6Xe9dM<wPs#@{!x#{fR3&wvv8Gs)J`-SmKljjD9pHcas;68#uf`lGS_6r)(HdU}(z;kgQ{Oq`QT~7=x%!aLb$^PwA<Jagqn_{fwmi5|U8-c|khqIlS+oadv>ZY~J-I&}uhTeSt~w_)PDU?A8FlrjIB5tDrX7Jf)H!hRDG#hjo{<bj5q`f)V`x4M&*Q9L'
        b'mb?K}Gc_yY3ZY|@W#ic}Z^d#hpC1Hjq;pd8Fkn^Ob=AdTz{jl8WO3YcjjfdAY{%BgW7`*bLO&$dDarkS$KEIgkh|}S!4c?dwcJX_rdH7JtY4Y3y<Ao5fKvq)54w_=4t4#7GpKl^c#rb0d1Qq_{4Xv)$;e3FkF7RrD2L2N?(Mc-CCBU$kkONDfF<#5e3N$Y?i(PwF|QWuds&`<@QVMlkKi4uvsP@w+O13h-e=a2p*Fq`eF2sgJ3)H+71i*hVJcS2WGxccCx2=!`95&Ibp64UZ9%ooYvf7JT%=NW`dYCCJ^`{|o?1P<62n!PUFeZSC|t7<IFzK|KnRENUmgXzyvyIa#CWek&?fw|ajAeI64sw_HO1?J%<*NP#>Bvga(f#8)>An)4cz=QR2SZjok)@~+m~4lwwjDzQXKmJUTbhbsHI+Ubir=cI?sdndIO6@_a*sMUV`#d%%&%Q4dY2J51Ej{U#RC>yE(7Pn_2p;qKFRq5cbZPSfDO0B4KD+?7_ENste>M85;i4)0*G6K^$hi;a(1JyO-fxthWBcm4K9~q^`z!f*+!&gyDmrRii6*k(i?&p=<TqSKrq%4Ra|U91e<6C#~xA9}w<4=X^(u>aczpeVqB@<Ayk2X${TFnF2czO$zT~e7vUlZ<bgi!hciN$83o~&#UCYU}c#l{Bhj)T;Ax#A4UuXn#CA!KV;KE^SGF|iL~<ziG^Po#QOn=#aOmq(WEsgaHv7fU76zQZNdw#d-#0nZ}v-PwUvLv1Hvg-BZ|tKQ=Zdn8ro0VB)M<3+D{E~0-(UYbtpnPthWDae)iKU6Mrg}yl$(SN^p6YXmI=*ooy9LKosu2{S;u?hx@?RM@O4^B@}kh=Wn&`x{-HyG@{{6xW)+dqhDF+4%@4pFnGY0r{O<5Pl7!l+s&2Vq=Qw{7nyIaJD&6YnH(hPjI%3}q+nm~8yKxi4(&kMf$%>F@)^C@jB_ifY6~Np'
        b'k6gX|Ck4R+mfpSwC!2}WTUP*Ox;aDm9kmmf%p*1Y7Jo6UIf~yEt0{`zHgpE@prvP^zrOB7ztG{L!)H~>;6(So?&@T)9!>QLM0cue?^ty-+$x&k;_&y{yddcsW~FRec`5f9#o@4|e&}JfN}(3dShJ1DVo{iaP;=x!*}$PX7<M8<bK1HTa+S-xs+)g-$TW!~<#x=`r&mx805HVAbt_x6rS8cAQ37wGkLbwsi+wO{M%c|rxly<v^42h*7WuJsuiuI@i!PG?vN`(BZ6(P-mPqZ9%!P4R;ThbHX+0#D>aeh=bkuTmvd~TQeLx=)!?yx9W#71tRNtcAzJ&>}PTc|=FydbIHs*w1$@6|4=bEVV8PL7jnu>@Buh#23B4{&gkWIV13;{r+Yld9}EH`LUk}?W&j2_SP=!F7@9QvtEgBvp+y>X%kksyS2<;^}lv|{lCP%T$3W+DlF^9taanPK=;|E=XW`c@wH%nP2LK*LN>dEl%cG6GpgV+(|2TEiBCSQz%MKoAA;(gUi?O#D1i8GSSIt7+qGbY|dsKD$XHj14YaGbItNAtD6r^(IW|CM;d)B?KiT&7&~_BGS>GG<zjf?u#Isx9@qC#fEzyG7k$xBH!*?Ap}t@V?MB}G-z>t2&1cOAiN&<!Jw{el`8?w$>viSvT&Kd+QKi|LVn9y)xL&(CFW)+P$ye2=TD9AvwIL=!BEdpCHpz+Be>X&nhkZ*ET9@k9NKRw=8rG{rE7}}GPmy?L7BhVE`W>t(y@lQ5kln~30B!qiml!m@eQ-On23yFQdU^q0U`4J=$8kztE*4m(gG}Lh2#fE+|RVO;7>wR(#kl?Ay1%l;yvaARfd+Pu(oiCWjJ1zJDOjsCAqAQl5n5M{Bpv#INeSL%CrIE=PPTQ0lsDpC|A7UqMe6x8@cO}(v5CwHv^g9fkMpBn=)3Bw=?Yn1pR`$=B6bn>3P%vA<RV7C?rQ?1p4^^7gnuc'
        b'6L9i}y4H_`^ihRbez(XA3Q`e9CHVpF@Al0dO0uSI{8V8vX00S!1StqgL_$`hQFNOrD@5&40G%%B6NMU)S&qSNvXOfg7vZXav{lb`ewxRn21l7T<*fkQC&_@>DK>La)MH6oH9IJLG5geA=;BS7I9UBzCoQ%4^@tI1#8<(!RADMsjWvc(m?Xe0S$~vAlx{BAB)AtA9`__l$hCl4mY8YBooVf&SSz9mS9VRJt8JpeSJQwN!twWs^Om5pz~mcvdvXjmj&VnS@Re@d1p)nK{fDRTbKbDwid(s&JrFB^23!gZFhZc*mcDiRhNB|f8SmJwSkSdw^F=RBYKUN)t-2BYO~Q5Y#VvHNz%X7ePp%^T<7@esFJf+V0Mp0N+)munFh26tu5ebq)7I&&N{c#=duKn6NVYEq)+$4rBp<uf7GOYjLuCP^N-`$0o@KQGAE?B8GLpnFS4~(eM*mdo&`}k}0QjU%!oYQT;#hl^AKQrtw1;jK(M9Gr!&aB%YjCP>E3EJC<MGSe?JVbgGGe8+;W>SGo<Q}OUmc#E9XS@z9F%;^Z3BTY*QP;WX&lO?V+aeN2NRzQ;cc4V9(xJhe=~x=7e2*Ow-aJpIo{SJTOxmBt9Rd8!7M;K<VC~-F?Xly(79!&SYN=L_Mj6V`jsUNynI@PtcjB0188-OV%@(yTT9zvHfpWg1b`|jW(@WqwB>;x#rb+agU3!k*e{02mm%4TRjM;UF&2Tzw}-z0LqE5Ui;i_}vRv8E4nb~nM;{*W!*U#Ubc@o<58~90*wce9ki{yVIXG98WI!8XYk29DqWfz{c1FH6q|)pUBlRW@wRE~G)y;HELm>KLR*?qfnK<)k7TDck06!~L2;%1BmJT?#9F*Oh@R9p5d(mK&Kk*Vd0M<9*&kE=Z!^e-vxvF`?{z}uFwrQ;s$6L+pmyHhy3;wdLEU=sMb1Q^uj>~OK#aTYRBS(t3cl^dvJN(OD>p)8E'
        b'gk*)@wq<S{V`K=~_rjk5osk}1!#_;VBSMtw^=JghQUL4|u6C~pp^)g`?*|Y5$c}a(4Rb|}TZ*qmAKX|A?|mp`oB6l&N1uYUa|)Vk%ED5r79=~=)VVvof*>RP#%<)JWAf+=@`DC45uWiYn1|IUTVdnd>R`T1#bhrgmPVYS<~81KlHi>HVhJda%trYL)tp4|4Qa-b*3cL?qKlCO1St$Hg-*rA8HU)UaQIa)J6+>egp?RtV;n+s?SuznUqe(3{hn-G%GY6c`RKighl?F;2Nb>gX&OdhSIiT&0JDXMfFoDkDb1oF9I)8W(@u5TUD!JpuUMhF1XZt&OLB#$$W4F^VE_k|6h`zaT{^uJHj-$hfQ7{cGt!uRG0d)h*GvSg`du1m3~!}NWU+=w%jmz8i?J$oG0UN;)K$gV`THwKTHPGn1LCmwyX7vx2x;?qvakp^{Z!ct=ILM1)G#u6sA~B0R$HFI<&N)KgfrhY1yU7lSI&;(l?HtN$rrF!73VNlgDot9P<-9=cJSG8j+%}Zs%vyj@egXwX4$d&l;{@zc80LV^0x!OA|eKi>_deTjC3x6JE|7a;jr~6(1f%2B9gFS=a-T*Us5&o_zfGE!XZvvqzv>NccE5*6<ldi&l}PX`IY*3HlDy0EX7Nv*=7Pvf7(kzX|x4y2o4Qb^3^;dttlSgH8xRoGm7_*4+a;feY&UW&zRKD(cQ8sAsM{=uOnRCj`v^0Jx=&hLr~+%QWz~HRc6qBYQeAb60oC*(~|)Lk1jbt6euQ3D{{OYdNTM!_48;%X;|497o`-encBk0WbpX=R>bQk)#5m-IF6;-Zv+9WWZsDDsnA}Y7%OxCQFVasn~1M?B>j#=5c(LU$IYJo521{B-Lka!O(a?hpAZ1YaGZ)Tn+|ARb7A(E>I$EOuF$cB;JOHQDx_xeUv)Q~jax6eV~guA?yY==r5^i|sSnL>l-v!heXb20zASd1!VG5&'
        b'T&K3?xHFi_eVc|~3SjKxw49LTSkd_!BxMwzbQ9Q^L<{d>OCtu>Vf$hV%Z2)5h>jT+=8dTs)|3brub0iomd8!P(#P@L%W%tt0DZGH*7E_0;~7>c>bNMmWu9jgc#9H0(6e<Y>)*8u?GHwQTo**d8y9y6G<=lzu%?e4Th*%sApf)1BH9'
    )
    raw = decompress(b85decode(table))
    n = 75007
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
    u = 5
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
    quads = []
    for code in ['H00', 'W00', 'H02', 'W10']:
        way,i,j = code
        check(way in ('H','W') and i in '0123' and j in '0123', 'four-row position')
        quads.append((way,int(i),int(j),read(6,6,3,6,2,6,2)))
    before = [z for z in quads if z[0]=='W']
    after = [z for z in quads if z[0]=='H']

    def quad(term,k,l,m):
        a,b,r = k
        _,c,s = l
        _,f,t = m
        if term[0]=='W':
            a,b,r,c,s,f,t = f,c,t,b,s,a,r
        u,v = term[3][a][b][r][c]
        return u[f][0]+t*u[f][1]+s*(v[f][0]+t*v[f][1])

    zero = (0,0,0)
    for term in quads:
        check(not quad(term,zero,zero,zero), 'four-row vacuum')
    six = read(259,12)
    check(before[0][1]==after[0][2]==0,'leading coordinate')
    for A0,B0,i,C0,j,D0,t,E0,h,F0,r0,v0 in six:
        check(all(0<=a<6 for a in (A0,B0,C0,D0,E0,F0)) and
              any((A0,B0,C0,D0,E0,F0)) and 0<=t<3 and
              all(b in (0,1) for b in (i,j,h,r0)), 'six-row shift')

    def components(k,l):
        # Positive copy of each matching coefficient followed by its
        # negative translate. Suppress factors with a zero central tag.
        for a,b,i,c,j,d,t,e,h,f,r,g in six:
            if k==(c,d,t) and l[1]==e and l[2]**h:
                yield True,a,b,i,j,f,r,g*l[2]**h
            if l==(c,d,t) and k[0]==b and k[2]**j:
                yield False,a,e,i,h,f,r,-g*k[2]**j

    def left_side(active,near,far,w,u):
        for plus,a,b,i,j,f,r,g in active:
            z=0
            if plus:
                if u and far[:2]==(a,b):
                    z=D**3*g*u*(far[2]**i)*(near[2]**j)
            elif w and near[0]==a:
                z=D*g*w*(near[2]**i)
            yield max(z,0)
            yield max(-z,0)

    def right_side(active,near,far,z,v):
        for plus,a,e,i,h,f,r,g in active:
            value=0
            if plus:
                if z and near[1]==f:
                    value=2*q*D**5*z*(near[2]**r)
            elif v and far[:2]==(e,f):
                value=2*q*D**7*v*(near[2]**h)*(far[2]**r)
            yield value
            yield -value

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
                    entry, far = l,k
                    direct_ids = [z[1] for z in before]
                    indices = [z[1] for z in pre]+direct_ids
                else:
                    entry, far = k,l
                    direct_ids = [z[2] for z in after]
                    indices = [z[2] for z in post]+direct_ids
                for j,v in enumerate(cols):
                    tail = tuple(back[i][j] for i in indices)
                    raw = tuple(int(i==j) for i in direct_ids)
                    result.add((v,entry if any(tail) or any(raw) else None,tail,
                                far if any(raw) else None,raw))
        Z = mul(J[k][:n],P[l])
        W[k,l] = [[Z[i][j]+D*D*J[l][i][j] for j in range(n)] for i in range(n)]

    # Lower-bound each x dot y/(R S). Round y/S down. Round x/R
    # up for negative multipliers and down for the others. The absolute
    # bound Q*(Q+length)<H leaves room for one packed limb after biasing by H.
    Q, H = 1<<30, 1<<63
    check(Q*(Q+n+2*len(pre)+4*len(before)+4*len(six))<H, 'packed width')
    tested = direct = 0
    for key,other in triples:
        a = key[0]
        active = list(components(key,other))
        X = []
        for v,tag,tail,far,raw in left[a]:
            x = list(v)
            for term,h in zip(pre,tail):
                z = D*h*bias(term,tag,key) if h else 0
                x.extend((max(z,0),max(-z,0)))
            for term,h,t in zip(before,tail[len(pre):],raw):
                z = D*h*quad(term,tag,key,other) if h else 0
                x.extend((max(z,0),max(-z,0)))
                z = D**3*t*quad(term,far,tag,key) if t else 0
                x.extend((max(z,0),max(-z,0)))
            x.extend(left_side(active,tag,far,tail[len(pre)],raw[0]))
            X.append(x)
        check(all(min(x)>=0 for x in X), 'left vector')
        R = max(map(sum,X))//Q+1

        def pack(values):
            return sum(v << (64*i) for i,v in enumerate(values))

        tops = H*pack([1]*len(X))
        rows = [(pack(v//R for v in row),pack((v+R-1)//R for v in row)) for row in zip(*X)]
        for k,l,rates in cases:
            if k!=key or l!=other: continue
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
            for v,tag,tail,far,raw in right[c]:
                y = [0]*n
                for i,j,t in sparse:
                    if v[j]: y[i] += t*v[j]
                for term,h in zip(post,tail):
                    if h:
                        z = 2*q*D*D*h*bias(term,l,tag)
                        y = [b-z*u for b,u in zip(y,A[k][term[1]])]
                for term,h,t in zip(after,tail[len(post):],raw):
                    u = term[1]
                    if h:
                        y[u] += 2*q*D**4*h*quad(term,k,l,tag)
                    if t:
                        z = 2*q*D**4*t*quad(term,l,tag,far)
                        y = [b-z*value for b,value in zip(y,A[k][u])]
                for term in pre:
                    z = 2*q*D*dot(P[l][term[2]],v)
                    y.extend((-z,z))
                for term in before:
                    u = term[2]
                    b = 2*q*D**3*v[u]
                    z = 2*q*D*dot(P[l][u],v)
                    y.extend((b,-b,-z,z))
                y.extend(right_side(active,tag,far,tail[len(post)],raw[0]))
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
