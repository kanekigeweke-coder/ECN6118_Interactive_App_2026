import streamlit as st
import matplotlib.pyplot as plt
import numpy as np
from models import Model
from plots import phase,evolution,export
st.set_page_config(page_title='ECN6118A | Laboratoire macroéconomique',layout='wide')
st.title('Laboratoire de macroéconomie dynamique')
st.caption('ECN6118A · Éléments de macroéconomie')
with st.sidebar:
    tp=st.radio('Travaux pratiques',['TP5','TP6','TP7','TP8','TP9'])
    gamma=st.radio('Productivité des dépenses',[.30,.02],format_func=lambda x:'Élevée' if x>.1 else 'Faible') if tp=='TP8' else 0.
    m=Model(tp,gamma)
    st.header('Scénario')
    change=st.slider('Variation (%)',-50,100,50 if tp=='TP7' else 20,5)
    anticipated=st.radio('Information',['Inattendu','Anticipé'],index=1 if tp=='TP5' else 0)=='Anticipé'
    temporary=st.radio('Durée',['Permanent','Temporaire'],index=1 if tp=='TP5' else 0)=='Temporaire'
    start=st.slider('Date de réalisation',1,30,10) if anticipated else 0
    end=start+st.slider('Durée du choc',1,40,10) if temporary else None
    st.header('Graphiques')
    arrows=st.checkbox('Flèches',True); saddle=st.checkbox('Direction stable (diagramme initial)',True)
    density=st.slider('Densité des flèches',7,23,15); zoom=st.slider('Marge du cadrage',.5,2.,1.,.1); offset=st.slider('Distance des lettres',8,30,12)
    horizon=st.slider('Horizon temporel',30,150,80)
q1=m.q0*(1+change/100)
try: d=m.simulate(q1,start,end)
except ValueError as e: st.error(str(e)); st.stop()
labor=tp=='TP6'; capital=m.capital; adjustment=labor or capital; qname='Z' if tp=='TP5' else 'r' if tp=='TP7' else 'w' if labor else 'G'; prod=r'ZG_t^\gamma' if tp=='TP8' else 'Z'; steadyprod=r'ZG^\gamma' if tp=='TP8' else 'Z'
st.header({'TP5':'TP5 (2025) — Coûts d’ajustement du capital : productivité','TP7':'TP7 — Coûts d’ajustement du capital : taux d’intérêt','TP6': 'TP6 — Coûts d’ajustement du travail','TP8':'TP8 — Dépenses publiques productives','TP9':'TP9 — Dépenses publiques non productives'}[tp])
def show(fig,key):
    st.pyplot(fig,use_container_width=True)
    a,b=st.columns(2)
    a.download_button('PNG',export(fig,'png'),key+'.png','image/png',key=key+'png')
    b.download_button('SVG',export(fig,'svg'),key+'.svg','image/svg+xml',key=key+'svg')
    plt.close(fig)
def draw(mode='combined',shock=False,regime=None,upto=None): return phase(m,d,mode,shock,regime,arrows,saddle,zoom,density,offset,upto)
base,shocktab,time=st.tabs(['1 · Construction','2 · Analyse du choc','3 · Évolution temporelle'])
with base:
    if capital:
        st.latex(r'k_t-k_{t-1}=\frac{q_t-1}{\psi}')
        st.latex(r'q_{t+1}-q_t=r_tq_t-(1+r_t)\alpha Z_t k_t^{\alpha-1}')
        st.latex(r'k^*=\left(\frac{(1+r)\alpha Z}{r}\right)^{\frac{1}{1-\alpha}},\qquad q^*=1')
        st.caption('Le capital hérité est prédéterminé ; le capital installé de la période inclut l’investissement courant. Le diagramme de transition représente le capital hérité pour visualiser le saut de q.')
    elif labor:
        st.latex(r'\Delta n_t=\frac{\lambda_t-1}{\psi},\qquad \Delta\lambda_t=\frac{(1-\beta)\lambda_t-(1-\alpha)Zn_t^{-\alpha}+w_t}{\beta}')
        st.latex(r'n^*=\left(\frac{(1-\alpha)Z}{w+1-\beta}\right)^{\frac{1}{\alpha}},\qquad \lambda^*=1')
    else:
        st.latex(r'K_{t+1}-K_t='+prod+r'K_t^\alpha-C_t-G_t')
        st.latex(r'C_{t+1}=\beta C_t\left(1+\alpha '+prod.replace('_t','_{t+1}')+r'K_{t+1}^{\alpha-1}\right)')
        st.latex(r'K^*=\left(\frac{\beta\alpha '+steadyprod+r'}{1-\beta}\right)^{\frac{1}{1-\alpha}},\qquad C^*='+steadyprod+r'(K^*)^\alpha-G')
    a,b=st.columns(2)
    with a:
        st.subheader('Locus et flèches horizontales'); st.latex(r'\Delta n_t=0\iff\lambda_t=1' if labor else r'\Delta k_t=0\iff q_t=1' if capital else r'\Delta K_t=0\iff C_t='+prod+r'K_t^\alpha-G_t'); st.write('Au-dessus : droite ; au-dessous : gauche.' if adjustment else 'Au-dessus : gauche ; au-dessous : droite.'); show(draw('horizontal'),'horizontal')
    with b:
        st.subheader('Locus et flèches verticales'); st.latex(r'\Delta\lambda_t=0\iff\lambda_t=\frac{(1-\alpha)Zn_t^{-\alpha}-w_t}{1-\beta}' if labor else r'\Delta q_t=0\iff q_t=\frac{1+r}{r}\alpha Z k_t^{\alpha-1}' if capital else r'\Delta C_t=0\quad\text{(convention graphique)}\quad K_t=K^*'); st.write('Au-dessus : haut ; au-dessous : bas.' if adjustment else 'À gauche : haut ; à droite : bas.'); show(draw('vertical'),'vertical')
    st.subheader('Diagramme combiné'); show(draw(),'initial'); st.write('Le chemin de selle est la direction de convergence vers A. Les trajectoires hors du chemin stable ne convergent pas vers A.')
    if not adjustment: st.caption('Convention du cours : locus de consommation vertical. La simulation utilise néanmoins l’équation d’Euler exacte avec K à la date suivante.')
with shocktab:
    st.subheader(f'Choc sur {qname} : {change:+d} %'); st.latex(qname+r'_0='+f'{m.q0:.3f}'+r',\qquad '+qname+r'_1='+f'{q1:.3f}')
    if capital:
        st.latex(r'\left.\frac{\partial q}{\partial Z}\right|_{\Delta q=0}=\frac{1+r}{r}\alpha k^{\alpha-1}>0' if tp=='TP5' else r'\left.\frac{\partial q}{\partial r}\right|_{\Delta q=0}=-\frac{\alpha Z k^{\alpha-1}}{r^2}<0')
        st.write('Le locus bleu monte avec Z et descend avec r. La droite verte reste fixe. Le capital converge vers son équilibre initial si le choc est temporaire.')
    elif labor: st.latex(r'\frac{\partial\lambda}{\partial w}\bigg|_{\Delta\lambda=0}=-\frac{1}{1-\beta}'); st.write('Le locus bleu se déplace vers le bas si le salaire augmente, vers le haut sinon. Le locus vert reste fixe.')
    elif tp=='TP9': st.latex(r'\frac{\partial C}{\partial G}\bigg|_{\Delta K=0}=-1'); st.write('Le locus bleu se déplace en sens opposé à G. Le locus vert reste fixe.')
    else: st.latex(r'\frac{\partial C}{\partial G}\bigg|_{\Delta K=0}=\gamma ZG^{\gamma-1}K^\alpha-1'); st.latex(r'\frac{dK^*}{dG}=\frac{\gamma K^*}{(1-\alpha)G}>0'); st.write('Le déplacement du locus bleu dépend de la productivité marginale des dépenses et du niveau de capital. Le locus vert se déplace dans le même sens que G.')
    st.write('A : équilibre initial. Les lettres suivantes suivent les dates distinctes de la transition. '+('Le retour final est en A.' if temporary else 'La trajectoire converge vers le nouvel équilibre.'))
    full=st.checkbox('Afficher toute la transition',True); t=st.slider('Date de la transition',0,min(horizon,len(d['x'])-1),0,disabled=full)
    regime=st.radio('Champ de flèches',['Automatique','Initial','Choc'],horizontal=True)
    q=m.q0 if regime=='Initial' else q1 if regime=='Choc' else float(d['q'][t if not full else -1])
    show(draw(shock=True,regime=q,upto=None if full else t),'shock')
    st.caption('Les courbes en pointillés correspondent au régime initial ; les courbes continues au régime du choc. Le champ de flèches correspond au régime sélectionné. Pour un choc temporaire, le cadrage privilégie la trajectoire effective ; le locus temporaire peut être hors cadre.')
with time:
    st.subheader('Trajectoires temporelles'); st.write('Les lignes verticales marquent les dates de l’annonce, de la réalisation et de la fin du choc, lorsqu’elles sont distinctes.')
    for i,(fig,label) in enumerate(evolution(m,d,horizon)): show(fig,f'evolution{i}')
