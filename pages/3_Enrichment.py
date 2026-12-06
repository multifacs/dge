from enrichr_analyzer import EnrichrAnalyzer
import streamlit as st
import pandas as pd
from st_cytoscape import cytoscape


st.title("Обогащение терминами генной онтологии")

# Check if group datasets exist in session state
# if 'group_datasets' not in st.session_state or not st.session_state.group_datasets:
#     st.warning("Please load and prepare datasets on the Load Data page first!")
#     st.stop()


# Ввод данных
if 'top_genes' in st.session_state and st.session_state.top_genes:
    # gene_input = st.text_area("Enter gene symbols (one per line)", "BRCA1\nTP53\nEGFR\nMYC\nCDKN2A")
    selected_genes = st.multiselect(
        f"Выберите гены для обогащения:",
        st.session_state.top_genes,
        default=st.session_state.top_genes,  # Show all by default
        key="phen_value_selector"
    )

    description = st.text_input("Описание анализа (необязательно)")
    library = st.selectbox("Выберите библиотеку для обогащения", [
                           "KEGG_2021_Human", "KEGG_2016", "GO_Biological_Process_2021"])

    if len(selected_genes) and st.button("Запустить анализ"):
        analyzer = EnrichrAnalyzer()

        # Получаем результаты
        with st.spinner("Анализ обогащения..."):
            results = analyzer.enrich(selected_genes, description, library)

        # Показываем таблицу
        st.subheader("Результаты обогащения")
        st.dataframe(results)

        showDesc = st.checkbox('Показать описание')

        if showDesc:
            st.markdown("""
        ### **Как создается сеть обогащения и что она показывает?**  

        Сеть обогащения (Enrichment Network) — это граф, который визуализирует связи между **генами** и **биологическими терминами** (например, путями KEGG или GO-терминами), полученными в результате анализа обогащения (например, через Enrichr). 
        
        ---
        
        **Значимость терминов (отражается в p-value)** — это статистическая мера того, насколько неслучайно заданный набор генов ассоциирован с конкретным биологическим термином (GO, pathway, доменом и т.д.).
        
        ---

        ## **1. Структура сети**
        Граф состоит из **двух типов узлов** и **ребер** между ними:  

        ### **🔵 Узлы (Nodes)**
        - **🔶 Термины (Квадраты)**  
        - Это результаты обогащения (например, "Bladder cancer", "MicroRNAs in cancer").  
        - **Цвет** показывает значимость: чем **краснее**, тем **меньше p-value** (более значимый термин).  
        - **Размер** может отражать количество связанных генов или комбинированный балл (Combined Score).  

        - **🔵 Гены (Круги)**  
        - Это гены из вашего исходного списка, которые попали в данный термин.  
        - Обычно отображаются **синим** цветом.  

        ### **🔗 Ребра (Edges)**  
        - Показывают, **какие гены входят в какой термин**.  
        - Если ген связан с несколькими терминами, это видно по количеству соединений.  

        ---

        ## **2. Как строится граф?**  
        1. **Из результатов Enrichr берутся топовые термины** (например, 20 самых значимых).  
        2. **Для каждого термина извлекаются гены**, которые в него входят.  
        3. **Создается граф** (`networkx.Graph`), где:  
        - **Термины → квадраты**  
        - **Гены → круги**  
        - **Ребра → связи "термин-ген"**  
        4. **Раскраска и позиционирование:**  
        - Термины раскрашиваются по **p-value** (красный = значимый).  
        - Гены всегда **синие**.  
        - Позиции узлов рассчитываются алгоритмом (`spring_layout`), чтобы связанные элементы были ближе.  

        ---

        ## **3. Что можно увидеть в таком графе?**  
        ✅ **Какие гены входят в несколько путей** (например, TP53 может быть и в раке, и в апоптозе).  
        ✅ **Какие термины самые значимые** (чем краснее, тем важнее).  
        ✅ **Есть ли кластеры** (группы терминов, связанных через общие гены).  

        ---

        ## **4. Пример интерпретации**  
        Допустим, у вас есть граф, где:  
        - **Термин "Bladder cancer"** (красный квадрат) связан с генами **TP53, EGFR**.  
        - **Термин "MicroRNAs in cancer"** (оранжевый квадрат) связан с **TP53, MYC**.  

        **Вывод:**  
        - **TP53** участвует в обоих процессах → возможно, ключевой ген.  
        - **"Bladder cancer"** более значим (краснее), чем **"MicroRNAs in cancer"**.  

        ---

        ### **Итог**  
        Сеть обогащения помогает **визуально** оценить:  
        1. **Какие гены наиболее важны** (много связей).  
        2. **Какие биологические процессы/пути наиболее релевантны** (цвет и размер узлов).  
        3. **Есть ли общие паттерны** (кластеры терминов).  

        Это гораздо удобнее, чем просто таблица с p-value! 🚀
        """)

        # Показываем сеть
        # st.subheader("Enrichment Network")
        analyzer.plot_enrichment_network(results)
        analyzer.plot_bar(results, figsize=(10, 6), P_VALUE=st.session_state.pval,
                          group1=st.session_state.group1, group2=st.session_state.group2)

        # --- Стилизация ---
        # stylesheet = [
        #     {
        #         "selector": ".term",
        #         "style": {
        #             "font-size": "10px",
        #             "text-valign": "center",
        #             "text-halign": "center",
        #             "border-width": 1,
        #             "border-color": "#666"
        #         }
        #     },
        #     {
        #         "selector": ".gene",
        #         "style": {
        #             "font-size": "8px",
        #             "text-valign": "center",
        #             "text-halign": "center"
        #         }
        #     },
        #     {
        #         "selector": "edge",
        #         "style": {
        #             "width": 1,
        #             "curve-style": "straight",
        #             "line-opacity": 0.5
        #         }
        #     }
        # ]

        # st.title("Интерактивная сеть обогащения генов")

        # elements = analyzer.create_cytoscape_elements(results)

        # # Отображение сети
        # selected = cytoscape(
        #     elements,
        #     stylesheet=stylesheet,
        #     layout={"name": "cose", "animate": True},
        #     key="enrichment_network"
        # )

        # # Вывод информации о выбранных элементах
        # if selected:
        #     st.subheader("Выбрано:")
        #     if selected["nodes"]:
        #         st.write(
        #             "**Узлы**:", ", ".join([n["data"]["label"] for n in selected["nodes"]]))
        #     if selected["edges"]:
        #         st.write(
        #             "**Ребра**:", ", ".join([e["data"]["id"] for e in selected["edges"]]))
