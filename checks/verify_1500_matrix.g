# Fully explicit model of the order-1500 counterexample as 4x4 matrices over GF(5).
# P = { M(u,t) = [[1, u^T J, t],[0, I_2, u],[0,0,1]] : u in F_5^2, t in F_5 },  J = [[0,1],[-1,0]]   (Heisenberg group 5^{1+2}_+)
# H = <A,B> <= SL(2,5), embedded as diag(1,h,1).
o := One(GF(5));;
A := [[0,-1],[1,1]] * o;;          # order 6
A2 := A^-1;;
# find B in SL(2,5) with B^2 = -I and B A B^-1 = A^-1 (lexicographically first)
B := fail;;
for a in [0..4] do for b in [0..4] do for c in [0..4] do for d in [0..4] do
  if B = fail then
    m := [[a,b],[c,d]] * o;
    if DeterminantMat(m) = o and m^2 = -IdentityMat(2, GF(5)) and m * A * m^-1 = A2 then B := m; Bint := [[a,b],[c,d]]; fi;
  fi;
od; od; od; od;
Print("A = [[0,-1],[1,1]] (order ", Order(A), "),  B = ", Bint, " (order ", Order(B), "),  |<A,B>| = ", Size(Group(A,B)), " ", StructureDescription(Group(A,B)), "\n");
emb := function(h) local M; M := IdentityMat(4, GF(5)); M{[2,3]}{[2,3]} := h; return M; end;;
Mu := function(u1, u2, t) local M; M := IdentityMat(4, GF(5));
  # u^T J = (u1,u2) * [[0,1],[-1,0]] = (-u2, u1)
  M[1][2] := -u2*o; M[1][3] := u1*o; M[1][4] := t*o; M[2][4] := u1*o; M[3][4] := u2*o; return M; end;;
gens := [Mu(1,0,0), Mu(0,1,0), emb(A), emb(B)];;
Print("generators (entries are integers mod 5):\n");
for g in gens do Print("  ", List(g, r -> List(r, IntFFE)), "\n"); od;
G := Group(gens);;
Print("|G| = ", Size(G), "  |Z(G)| = ", Size(Centre(G)), "\n");
Gp := Image(IsomorphismPermGroup(G));; Gp := Image(SmallerDegreePermutationRepresentation(Gp));;
Print("isomorphic to PcGroupCode(441405682351099088909881586723983679,1500): ", IsomorphismGroups(Gp, PcGroupCode(441405682351099088909881586723983679, 1500)) <> fail, "\n");
irr := IrrDixonSchneider(Gp);; cc := ConjugacyClasses(Gp);;
Print("classes = ", Length(cc), "  degrees = ", Collected(List(irr, x -> x[1])), "\n");
Print("Gamma_e(G) = ", Sum(irr, x -> x[1]), "   s(G) = ", Sum(irr, x -> Sum(ValuesOfClassFunction(x))), "\n");
colsums := List([1..Length(cc)], j -> Sum(irr, x -> x[j]));;
Print("column sums (element order, class size, column sum): ", List([1..Length(cc)], j -> [Order(Representative(cc[j])), Size(cc[j]), colsums[j]]), "\n");
Print("sum of column sums = ", Sum(colsums), "\n");
