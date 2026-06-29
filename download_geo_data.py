#!/usr/bin/env python3
"""
GEO数据集批量下载器
用于在能访问NCBI的电脑上下载脓毒症GEO数据
"""
import urllib.request
import urllib.error
import gzip
import os
import sys
import time
import socket

# 数据集配置
DATASETS = {
    "GSE65682": {
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE65nnn/GSE65682/matrix/GSE65682_series_matrix.txt.gz",
        "dir": "GSE65682",
        "size_mb": 107,
        "desc": "训练集-全血(707样本,28天生存)"
    },
    "GSE95233": {
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE95nnn/GSE95233/matrix/GSE95233_series_matrix.txt.gz",
        "dir": "GSE95233",
        "size_mb": 35,
        "desc": "训练集-PBMC(203样本)"
    },
    "GSE13904": {
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE13nnn/GSE13904/matrix/GSE13904_series_matrix.txt.gz",
        "dir": "GSE13904",
        "size_mb": 51,
        "desc": "验证集-全血"
    },
    "GSE167363": {
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE167nnn/GSE167363/matrix/GSE167363_series_matrix.txt.gz",
        "dir": "GSE167363",
        "size_mb": 80,
        "desc": "单细胞数据-PBMC"
    }
}

def download_file(url, dest_path, timeout=600):
    """下载文件，带进度显示"""
    req = urllib.request.Request(
        url,
        headers={
            'User-Agent': 'Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36'
        }
    )
    
    try:
        with urllib.request.urlopen(req, timeout=timeout) as response:
            total = int(response.headers.get('content-length', 0))
            downloaded = 0
            chunk_size = 8192
            
            with open(dest_path, 'wb') as f:
                while True:
                    chunk = response.read(chunk_size)
                    if not chunk:
                        break
                    f.write(chunk)
                    downloaded += len(chunk)
                    
                    # 显示进度
                    if total > 0:
                        pct = downloaded * 100 / total
                        bar_len = 40
                        filled = int(bar_len * downloaded // total)
                        bar = '█' * filled + '░' * (bar_len - filled)
                        sys.stdout.write(f'\r  [{bar}] {pct:.1f}% ({downloaded/1e6:.1f}/{total/1e6:.1f} MB)')
                    else:
                        sys.stdout.write(f'\r  已下载: {downloaded/1e6:.1f} MB')
                    sys.stdout.flush()
                
            sys.stdout.write('\n')
            return True
            
    except (urllib.error.URLError, socket.timeout) as e:
        print(f'\n  下载失败: {e}')
        # 删除不完整文件
        if os.path.exists(dest_path) and os.path.getsize(dest_path) < 1000:
            os.remove(dest_path)
        return False

def main():
    base_dir = r"H:\data\.openclaw\workspace\sepsis_project\data\geo"
    
    print("=" * 60)
    print("  GEO 脓毒症数据集批量下载")
    print("=" * 60)
    print()
    
    successful = 0
    failed = 0
    
    for gse_id, info in DATASETS.items():
        print(f"\n{'─' * 50}")
        print(f"  [{gse_id}] {info['desc']}")
        print(f"  大小: ~{info['size_mb']} MB")
        print(f"  目标: {gse_id}/{gse_id}_series_matrix.txt.gz")
        print(f"{'─' * 50}")
        
        dest_dir = os.path.join(base_dir, info["dir"])
        os.makedirs(dest_dir, exist_ok=True)
        dest_file = os.path.join(dest_dir, f"{gse_id}_series_matrix.txt.gz")
        
        # 检查是否已存在
        if os.path.exists(dest_file) and os.path.getsize(dest_file) > 10000:
            size_mb = os.path.getsize(dest_file) / 1e6
            print(f"  ✓ 已存在 ({size_mb:.1f} MB), 跳过")
            successful += 1
            continue
        
        print(f"  开始下载...")
        start = time.time()
        
        if download_file(info["url"], dest_file):
            elapsed = time.time() - start
            size_mb = os.path.getsize(dest_file) / 1e6
            speed = size_mb / elapsed if elapsed > 0 else 0
            print(f"  ✓ 完成! {size_mb:.1f} MB, 用时{elapsed:.0f}s ({speed:.1f} MB/s)")
            successful += 1
        else:
            print(f"  ✗ 下载失败")
            failed += 1
    
    print(f"\n{'=' * 60}")
    print(f"  下载完成: {successful} 成功, {failed} 失败")
    print(f"{'=' * 60}")
    
    if failed > 0:
        print(f"\n  如果批量下载失败, 可以手动下载:")
        for gse_id, info in DATASETS.items():
            dest_dir = os.path.join(base_dir, info["dir"])
            print(f"  {gse_id}: {info['url']}")
            print(f"  放入: {os.path.join(dest_dir, f'{gse_id}_series_matrix.txt.gz')}")
    
    return 0 if failed == 0 else 1

if __name__ == "__main__":
    sys.exit(main())
