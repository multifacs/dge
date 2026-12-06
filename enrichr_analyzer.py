import json
import requests
import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.patheffects as path_effects
import streamlit as st
import numpy as np

# import streamlit as st
from st_cytoscape import cytoscape
# import pandas as pd
import matplotlib.colors as mcolors
# import matplotlib.pyplot as plt


class EnrichrAnalyzer:
    """
    Расширенный класс для анализа обогащения генов с визуализацией сети
    """

    BASE_URL = 'http://amp.pharm.mssm.edu/Enrichr/'

    def __init__(self):
        pass

    def _add_gene_list(self, gene_list: list, description: str) -> dict:
        """Добавляет список генов в Enrichr"""
        genes_str = '\n'.join(gene_list)
        payload = {
            'list': (None, genes_str),
            'description': (None, description)
        }
        response = requests.post(self.BASE_URL + 'addList', files=payload)
        if not response.ok:
            raise Exception(f'Error adding gene list: {response.status_code}')
        return json.loads(response.text)

    def _get_enrichment_results(self, user_list_id: str, library: str) -> dict:
        """Получает результаты обогащения"""
        query = f'enrich?userListId={user_list_id}&backgroundType={library}'
        response = requests.get(self.BASE_URL + query)
        if not response.ok:
            raise Exception(
                f'Error getting enrichment results: {response.status_code}')
        return json.loads(response.text)

    def enrich(self, gene_list: list, description: str, library: str,
               top_terms: int = 20) -> pd.DataFrame:
        """
        Выполняет анализ обогащения с ограничением по количеству терминов

        Args:
            top_terms: количество топовых терминов для возврата
        """
        job_id = self._add_gene_list(gene_list, description)
        results = self._get_enrichment_results(job_id['userListId'], library)
        df = self._parse_enrichment_results(results, library)
        return df.head(top_terms)

    def _parse_enrichment_results(self, results: dict, library: str) -> pd.DataFrame:
        """Парсит JSON-результаты в DataFrame"""
        if library not in results:
            raise ValueError(f"Library {library} not found in results")

        records = []
        for item in results[library]:
            records.append({
                'Rank': item[0],
                'Term': item[1],
                'P-value': item[2],
                'Z-score': item[3],
                'Combined Score': item[4],
                'Genes': item[5],
                'Adjusted P-value': item[6],
                'Old P-value': item[7],
                'Old Adjusted P-value': item[8]
            })

        df = pd.DataFrame(records)
        df['-log10(P-value)'] = -np.log10(df['P-value'])
        return df.sort_values('P-value')

    def plot_enrichment_network(self, df: pd.DataFrame, figsize=(12, 12)):
        """
        Строит сеть обогащения с улучшенной визуализацией.

        Args:
            df: DataFrame с результатами обогащения (колонки: Term, P-value, Genes)
            figsize: размер фигуры (рекомендуется не менее 12x12 для сложных сетей)
        """
        G = nx.Graph()

        # Добавляем узлы и ребра
        for _, row in df.iterrows():
            term = row['Term']
            # Перенос длинных терминов (макс. 3 строки по 25 символов)
            wrapped_term = '\n'.join([term[i:i+25]
                                     for i in range(0, min(len(term), 75), 25)])
            G.add_node(wrapped_term, type='term',
                       pvalue=row['P-value'], raw_term=term)

            for gene in row['Genes']:
                G.add_node(gene, type='gene')
                G.add_edge(wrapped_term, gene)

        # Разделяем узлы по типам
        term_nodes = [n for n, attrs in G.nodes(
            data=True) if attrs['type'] == 'term']
        gene_nodes = [n for n, attrs in G.nodes(
            data=True) if attrs['type'] == 'gene']

        # Позиционирование с увеличенным расстоянием (k=0.5)
        pos = nx.spring_layout(G, k=0.5, iterations=100, seed=42)

        # Создаем фигуру
        fig, ax = plt.subplots(figsize=figsize)

        # --- Визуализация ---
        # 1. Термины (квадраты с цветом по p-value)
        term_colors = [G.nodes[n]['pvalue'] for n in term_nodes]
        term_nodes_draw = nx.draw_networkx_nodes(
            G, pos,
            nodelist=term_nodes,
            node_color=term_colors,
            node_size=1500,  # Увеличиваем размер для текста
            cmap=plt.cm.Reds_r,  # Инвертируем: красный = значимо
            vmin=0, vmax=0.1,  # Фиксируем диапазон p-value
            alpha=0.9,
            node_shape="s",
            edgecolors='grey',
            linewidths=0.5
        )

        # 2. Гены (круги)
        nx.draw_networkx_nodes(
            G, pos,
            nodelist=gene_nodes,
            node_color='skyblue',
            node_size=400,
            alpha=0.7,
            node_shape="o"
        )

        # 3. Ребра (тонкие и прозрачные)
        nx.draw_networkx_edges(
            G, pos,
            width=0.8,
            alpha=0.15,
            edge_color='gray'
        )

        # 4. Подписи терминов (с переносами)
        nx.draw_networkx_labels(
            G, pos,
            labels={n: n for n in term_nodes},
            font_size=9,
            font_family='sans-serif',
            font_weight='bold',
            verticalalignment='center'
        )

        # 5. Подписи генов (меньшим шрифтом)
        nx.draw_networkx_labels(
            G, pos,
            labels={n: n for n in gene_nodes},
            font_size=7,
            font_family='sans-serif',
            alpha=0.9
        )

        # Цветовая шкала
        sm = plt.cm.ScalarMappable(
            cmap=plt.cm.Reds_r,
            norm=plt.Normalize(vmin=0, vmax=0.1)  # Фиксированный диапазон
        )
        sm.set_array([])
        plt.colorbar(
            sm,
            ax=ax,
            label='P-value (меньше = значимее)',
            shrink=0.6,
            pad=0.01
        )

        plt.title("Сеть обогащения генов", fontsize=14, pad=20)
        plt.axis('off')
        plt.tight_layout()  # Автоматическая подгонка

        # Для Streamlit
        st.pyplot(fig)
        plt.close()

    # --- Цвет по p-value ---
    def _get_pvalue_color(self, pvalue: float) -> str:
        norm = mcolors.Normalize(vmin=0, vmax=0.1)
        cmap = plt.cm.Reds
        return mcolors.to_hex(cmap(norm(pvalue)))

    # --- Генерация элементов сети из DataFrame ---
    def create_cytoscape_elements(self, df: pd.DataFrame):
        elements = []

        # Добавляем узлы для терминов
        for _, row in df.iterrows():
            term_id = f"term_{row['Term'][:10]}"  # Уникальный ID
            color = self._get_pvalue_color(row['P-value'])

            elements.append({
                "data": {
                    "id": term_id,
                    # Перенос каждые 15 символов
                    "label": "\n".join([row['Term'][i:i+15] for i in range(0, min(len(row['Term']), 30), 15)]),
                    "type": "term",
                    "pvalue": row['P-value'],
                    "genes": ", ".join(row['Genes'])
                },
                "classes": "term",
                "style": {
                    "background-color": color,
                    "width": 40,
                    "height": 40,
                    "shape": "rectangle",
                    "text-wrap": "wrap",
                    "text-max-width": "100px"
                }
            })

            # Добавляем узлы для генов и ребра
            for gene in row['Genes']:
                elements.append({
                    "data": {"id": gene, "label": gene, "type": "gene"},
                    "classes": "gene",
                    "style": {
                        "background-color": "#A9D0F5",
                        "width": 20,
                        "height": 20,
                        "shape": "ellipse"
                    }
                })

                elements.append({
                    "data": {
                        "source": term_id,
                        "target": gene,
                        "id": f"{term_id}->{gene}"
                    },
                    "style": {"line-color": "#D3D3D3"}
                })

        return elements

    def plot_bar(self, df, figsize=(10, 6), P_VALUE=0.05, group1='1', group2='2'):
        df = df.sort_values("-log10(P-value)", ascending=True)
        # Создание графика
        fig, ax = plt.subplots(figsize=figsize)
        bars = ax.barh(
            df["Term"],
            df["-log10(P-value)"],
            # Градиент plasma
            color=plt.cm.plasma(df["-log10(P-value)"] /
                                max(df["-log10(P-value)"])),
            height=0.6
        )

        # Перенос подписей терминов ВНУТРЬ столбиков
        for bar, term in zip(bars, df["Term"]):
            print(bar)
            width = bar.get_width()
            ax.text(
                # width * 0.05,  # Отступ от левого края столбика (5% ширины)
                0.5,
                bar.get_y() + bar.get_height() / 2,  # Центр по вертикали
                term,  # Текст (значение Term)
                ha='left',
                va='center',
                color='black',  # Белый текст для контраста
                fontsize=10,
                # fontweight='bold'
                path_effects=[path_effects.withStroke(linewidth=1.5, foreground='white')]
            )

        # Оформление
        ax.set_xlabel("-log10(P-value)", fontsize=12)
        ax.set_ylabel("Термины", fontsize=12)
        ax.set_title(
            f"Анализ обогащения терминами генной онтологии ({group1} vs {group2})", fontsize=14)
        ax.axvline(x=-np.log10(P_VALUE), color="red",
                   linestyle="--", label=f"p={P_VALUE}")
        ax.legend()

        # Убираем подписи оси Y (так как они уже внутри столбиков)
        ax.set_yticklabels([])
        ax.set_ylabel(None)

        # Отображение в Streamlit
        st.pyplot(fig)
