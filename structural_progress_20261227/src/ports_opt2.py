from ports_opt import *
U=np.zeros((len(names),24))
for row,name in enumerate(names):
    a,b=name.split(',')
    for x,y in [(a,b),(b,a)]:
        for i in range(2):
            if x[i] in "DZ" and y[i] in "PN":
                U[row,12*chars.index(x[i])+2*chars.index(x[1-i])+'PN'.index(y[i])]+=1
def probs2(z):
    t=np.exp(z[:12]);v=np.exp(z[12:])
    return C+U[:,::2]@t+U[:,1::2]@(1/t)+V[:,:36]@v+(V[:,36:72]+V[:,72:108])@(1/v)
def jac2(z):
    t=np.exp(z[:12]);v=np.exp(z[12:])
    return np.hstack([U[:,::2]*t-U[:,1::2]/t,V[:,:36]*v-(V[:,36:72]+V[:,72:108])/v])
def fit2():
    z=np.log(np.r_[np.full(12,.55),np.ones(36)])
    for beta in [25.,500.,1e4]:
        def cost(x):
            r=beta*(probs2(x)-s);f=logsumexp(r)
            return f/beta,np.exp(r-f)@jac2(x)
        q=minimize(cost,z,jac=True,method='BFGS',options={'maxiter':100,'gtol':1e-8})
        z=q.x
        print(beta,max(probs2(z))-s,flush=True)
    # seek strict margin outside the equality rows
    ids=[i for i,nm in enumerate(names) if nm not in ('DP,DP','NN,NN')]
    def fun(t):
        z=t[:-1].copy();z[14]=0;return z
    def con(t):
        return t[-1]-probs2(fun(t))[ids]
    def jaco(t):
        a=np.c_[-jac2(fun(t))[ids],np.ones(len(ids))];a[:,14]=0;return a
    q=minimize(lambda t: (t[-1],np.r_[np.zeros(48),1.]),np.r_[z,max(probs2(z))],jac=True,method='SLSQP',constraints=[dict(type='ineq',fun=con,jac=jaco)],options={'maxiter':70,'ftol':1e-12})
    z=fun(q.x)
    print(q.message,np.exp(z[:12]),np.exp(z[12:]).reshape(6,6))
    print('top',[(names[i],round(float(probs2(z)[i]),10)) for i in np.argsort(-probs2(z))[:20]])
    np.save('data/types.npy',z)
    return z
if __name__=='__main__':fit2()
