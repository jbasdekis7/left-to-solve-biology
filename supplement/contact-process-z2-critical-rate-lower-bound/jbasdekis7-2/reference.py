"""Arithmetic corollaries of the particular reference totals listed in README.md."""
from fractions import Fraction as Q
if not __debug__: raise RuntimeError("Assertions required")
# Intervals and source constants checked separately in meeting.
b,g=Q(4839059,10**7),Q(-9979731,2*10**7)
wide,cost=Q(2439651,5000000),Q(-86847,200000)
print("Relative susceptibility lower coefficient",1/wide,"additive term",-cost/wide)
assert 1/wide>Q("2.04947") and cost<0
p,q,D=7979,20000,2**18
l=Q(p,q)
assert Q(7979,20000)<=l<Q(2,5)
assert 1-1/(4*l)>=Q(37333,100000) and 1/(4*l)>=Q(5,8)
eligible=51825213725
saving=eligible*q//(q+4*p)
assert 52711909104-saving==32746883400
published=-90132850447483676427
weighted=4463204315755448
raw=published+p*D*saving
adjustment=Q(q*D*eligible,4)
assert raw-adjustment<=published<0
X=(q*D*weighted+adjustment)/(adjustment-raw)
print("Conditional on the reference totals, susceptibility at",l,"is at most",X)
J=b*X+g
assert J>1
endpoint=min(Q(2,5),l*J/(J-1))
print("Lower endpoint from the reference totals",endpoint)
assert endpoint>=Q("0.39895409761610")

p,q=4987,12500
eligible=84873616546
saving=577*eligible//1000
assert saving==48972076747 and 86018574874-saving==37046498127
weighted=2*6344218877669317-8222789244463782
assert weighted==4465648510874852
l=Q(p,q)
assert Q(7979,20000)<=l<Q(2,5)
raw=-50217619338542454115+p*D*saving
adjustment=Q(q*D*eligible,4)
assert raw-adjustment==-55724296148325766499
X=(q*D*weighted+adjustment)/(adjustment-raw)
J=b*X+g
assert J>1
endpoint=min(Q(2,5),l*J/(J-1))
print("Conditional on the 0.39896 replay values, X <=",X,"lower endpoint",endpoint)
assert endpoint>=Q("0.39896313965275")
