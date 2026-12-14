/*
Author: Liam (0xLiam0920)
Namespace: data_import
Purpose: This file allows users to import data from CSV BIn and FITS files
Status: drafted
*/
#pragma once

#include <QDebug>
#include <QFile>
#include <QStringList>
#include <QTextStream>
#include <QVector>

namespace data_import {

inline QVector<QVector<double>> parseCSV(const QString& path) {
    QVector<QVector<double>> rows;
    QFile f(path);
    if (!f.open(QIODevice::ReadOnly | QIODevice::Text)) {
        qWarning().noquote() << "[import] Could not open CSV:" << path;
        return rows;
    }
    QTextStream in(&f);
    bool headerPending = true;
    while (!in.atEnd()) {
        const QString line = in.readLine().trimmed();
        if (line.isEmpty() || line.startsWith('#')) continue;
        if (headerPending) { headerPending = false; continue; }
        const QStringList parts = line.split(',');
        QVector<double> row;
        for (const QString& p : parts) {
            bool ok;
            double v = p.trimmed().toDouble(&ok);
            if (ok) row.append(v);
        }
        if (!row.isEmpty()) rows.append(row);
    }
    return rows;
}

// The primary HDU has no image data but its provenance can/probably will span multiple 2880-byte blocks.
inline qint64 fitsDataOffset(const QString& path, int* nRows) {
    *nRows = 0;
    QFile f(path);
    auto fail = [&]() -> qint64 {
        qWarning().noquote() << "[import] Invalid or unreadable table FITS:" << path;
        return -1;
    };
    if (!f.open(QIODevice::ReadOnly)) return fail();

    int rows = -1;
    qint64 rowBytes = -1;
    for (int hdu = 0; hdu < 2; ++hdu) {
        int axes = -1;
        bool correctType = false;
        while (true) {
            const QByteArray card = f.read(80);
            if (card.size() != 80) return fail();
            const QByteArray key = card.left(8).trimmed();
            const QByteArray value = card.mid(10, 20).trimmed();
            if (key == "END") break;
            if (hdu == 0 && key == "SIMPLE") correctType = value == "T";
            if (hdu == 1 && key == "XTENSION") correctType = value == "'BINTABLE'";
            bool ok = false;
            if (key == "NAXIS") {
                axes = value.toInt(&ok);
                if (!ok) return fail();
            }
            if (hdu == 1 && key == "NAXIS2") {
                rows = value.toInt(&ok);
                if (!ok || rows < 0) return fail();
            }
            if (hdu == 1 && key == "NAXIS1") {
                rowBytes = value.toLongLong(&ok);
                if (!ok || rowBytes < 0) return fail();
            }
        }
        if (!correctType || axes != (hdu == 0 ? 0 : 2)) return fail();
        const qint64 nextBlock = ((f.pos() + 2879) / 2880) * 2880;
        if (nextBlock > f.size() || !f.seek(nextBlock)) return fail();
    }
    if (rows < 0 || rowBytes < 0 ||
        (rowBytes > 0 && rows > (f.size() - f.pos()) / rowBytes))
        return fail();
    *nRows = rows;
    return f.pos();
}

} 
