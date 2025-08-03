from bs4 import BeautifulSoup
import pandas as pd
import re, sys

# Load the HTML file
input_html = sys.argv[1]
sp_prefix = sys.argv[2]

with open(input_html, "r", encoding="utf-8") as f:
    soup = BeautifulSoup(f, "lxml")

# Find the Commons tab
commons_tab = soup.find("div", {"id": "commonstab"})
if not commons_tab:
    raise Exception("Commons tab not found.")

# Find all gene sections (each starts with <h2>Gene name: X)
gene_sections = commons_tab.find_all("h2")
output_rows = []
# Iterate through each gene block
for gene_header in gene_sections:
    gene_name_match = re.search(r"Gene\s*names?:\s*(.+)", gene_header.text.strip())
    if not gene_name_match:
        continue
    gene_name = gene_name_match.group(1).strip()
    table = gene_header.find_next("table", class_="listtblhead")
    if not table:
        continue
    # Extract headers and data
    headers = [th.get_text(strip=True) for th in table.find_all("th")]
    rows = []
    for tr in table.find_all("tr")[1:]:
        cells = [td.get_text(strip=True).replace('\xa0', ' ') for td in tr.find_all("td")]
        if cells:
            rows.append(cells)
    # Convert to DataFrame
    df = pd.DataFrame(rows, columns=headers)
    # Skip if too few rows
    if df.shape[0] < 4:
        continue
    # Exclude first row and last two rows
    filtered_df = df.iloc[:-2].copy()
    for _, row in filtered_df.iterrows():
        try:
            count_str = row.iloc[-2]
            num, denom = map(int, count_str.split('/'))
            percentage_str = row.iloc[-1]
            perc = float(percentage_str.split()[0])
            if denom <= 20 or perc <= 60:
                continue
            # Get all values except last 2 columns (Count, Percentage)
            position = set(row.iloc[:-2].values)
            position = max(position, key=len)
            output_rows.append({
                'Gene': gene_name,
                'RNA Editing Site': position,
                'Raw Count': count_str,
                'Percentage': f"{perc}%"
            })
        except Exception:
            continue  # Skip malformed rows


# Compile final DataFrame
out_df = pd.DataFrame(output_rows)
out_df.to_csv(sp_prefix+".PREPACT.csv", index=False)
