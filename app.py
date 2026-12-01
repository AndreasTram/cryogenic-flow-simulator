import streamlit as st
from model import Config, Model
st.set_page_config(page_title='Cryogenic Flow & Chilldown',layout='wide')
st.title('Cryogenic Flow & Chilldown Simulator')
st.warning('Screening model only. Prescribed linear pressure profile, equilibrium phases, no choking check, no transient fluid inventory or validated boiling correlation. Not for safety or final sizing.')
c=Config()
with st.sidebar:
    st.header('Tank / outlet')
    c.fluid=st.selectbox('Fluid',['ParaHydrogen','Hydrogen','Nitrogen'],format_func=lambda f: {'ParaHydrogen':'LH₂ / GH₂ (ParaHydrogen)','Hydrogen':'LH₂ / GH₂ (Normal Hydrogen)','Nitrogen':'LN₂ / GN₂ (Nitrogen)'}[f])
    c.pin=1e5*st.number_input('Tank pressure [bar(a)]',value=3.,min_value=.08)
    c.pout=1e5*st.number_input('Back pressure [bar(a)]',value=1.,min_value=.08)
    mode=st.radio('Inlet',['Subcooled liquid','Saturated liquid'])
    c.sub=st.number_input('Subcooling [K]',min_value=0.,value=1.) if mode=='Subcooled liquid' else 0.
    st.header('Geometry and material')
    c.D=1e-3*st.number_input('Inner diameter [mm]',value=10.,min_value=.1)
    c.L=st.number_input('Length [m]',value=5.,min_value=.01)
    c.wall=1e-3*st.number_input('Wall thickness [mm]',value=1.,min_value=.01)
    c.rough=1e-6*st.number_input('Roughness [µm]',value=1.,min_value=0.)
    c.kw=st.number_input('Wall conductivity [W/m K]',value=15.,min_value=.001)
    c.rho_w=st.number_input('Wall density [kg/m³]',value=8000.,min_value=1.)
    c.cp_w=st.number_input('Effective wall cp [J/kg K]',value=450.,min_value=1.)
    c.ins=1e-3*st.number_input('Insulation thickness [mm]',value=20.,min_value=0.)
    c.ki=st.number_input('Insulation conductivity [W/m K]',value=.025,min_value=.00001,format='%.5f')
    st.header('Thermal boundary')
    c.ambient=st.number_input('Ambient temperature [K]',value=293.15,min_value=14.)
    c.ho=st.number_input('External HTC [W/m² K]',value=10.,min_value=.01)
    c.hi=st.number_input('Effective internal HTC [W/m² K]',value=150.,min_value=.01)
    c.n=st.slider('Axial cells',5,60,20)
    c.initial=st.number_input('Initial wall temperature [K]',value=293.15,min_value=14.)
    c.duration=st.number_input('Duration [s]',value=120.,min_value=.1)
    c.dt=st.number_input('Maximum timestep [s]',value=2.,min_value=.01)
    run=st.button('Run simulation',type='primary')
if run:
    st.session_state.pop('steady',None)
    st.session_state.pop('transient',None)
    try:
        model=Model(c)
        with st.spinner('Solving steady state...'):
            df=model.solve()
        st.session_state['steady']=df
        st.session_state['result_fluid']=c.fluid
        with st.spinner('Solving quasi-steady chilldown...'):
            tr,w=model.transient()
        st.session_state['transient']=(tr,w)
    except Exception as e: st.error(str(e))
if 'steady' in st.session_state:
    st.subheader('Results: '+st.session_state['result_fluid'])
    a,b=st.tabs(['Steady state','Transient chilldown'])
    with a:
        df=st.session_state.steady; r=df.iloc[-1]
        for col,(label,val) in zip(st.columns(4), [('Mass flow [g/s]',r.mdot_kg_s*1000),('Liquid [g/s]',r.liquid_kg_s*1000),('Gas [g/s]',r.gas_kg_s*1000),('Gas mass [%]',100*r.x_gas)]): col.metric(label,f'{val:.3f}')
        for col,(label,val) in zip(st.columns(3), [('Liquid [L/s]',r.liquid_L_s),('Gas [L/s]',r.gas_L_s),('Heat input [W]',df.Q_W.sum())]): col.metric(label,f'{val:.3f}')
        for cols in [['T_K','wall_K'],['p_bar'],['x_gas','x_liquid'],['liquid_L_s','gas_L_s']]: st.line_chart(df.set_index('z_m')[cols])
        st.dataframe(df); st.download_button('Steady CSV',df.to_csv(index=False),'steady.csv')
    with b:
        if 'transient' in st.session_state:
            tr,w=st.session_state.transient
            for cols in [['T_K','wall_min_K','wall_max_K'],['liquid_kg_s','gas_kg_s'],['liquid_L_s','gas_L_s'],['x_gas','x_liquid'],['gas_total_kg']]: st.line_chart(tr.set_index('time_s')[cols])
            st.subheader('Wall temperature along pipe'); st.line_chart(w)
            st.dataframe(tr); st.download_button('Transient CSV',tr.to_csv(index=False),'transient.csv'); st.download_button('Wall CSV',w.to_csv(),'wall.csv')
